"""Compare GeneralFF with stored OpenMM single points or run a live attribution study."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import h5py
import numpy as np

from codata2022 import BOHR_NM, ELECTRON_MASS_U, HARTREE_KJ_MOL


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = HERE / "data"
EXAMPLE = ROOT / "docs/modules/pimd/doc_guide/examples/generalff-nve.json"
CASES = ("lj6", "bonded4", "ions6", "water4", "periodic_chain5")


def case_input(name):
    case = json.loads(EXAMPLE.read_text())
    model = case["model"]
    assert case["solver"]["dt"] == "0.25 fs" and case["solver"]["integrator"] == "velocity_verlet"
    assert case["control"]["nstep"] == 100 and case["initialization"] == {
        "position": "reference",
        "momentum": "zero",
    }
    assert model["r_cutoff"] == "8 angstrom" and model["ewald_kmax"] == 14
    assert model["electrostatics_backend"] == "ewald" and not model["dispersion_correction"]
    np.testing.assert_allclose(model["ewald_alpha"], 0.5263009708598366, rtol=0, atol=1e-15)
    if name != "periodic_chain5":
        del model["input_prmtop"], model["input_inpcrd"]
        model.update(
            input_format="gromacs", input_top=str(DATA / (name + ".top")), input_gro=str(DATA / (name + ".gro"))
        )
    return case


def evaluate(probe, models, positions=None):
    requests = [{"model": model} for model in models]
    if positions is not None:
        assert len(positions) == len(requests)
        for request, xyz in zip(requests, positions):
            request["position_nm"] = xyz.ravel().tolist()
    result = subprocess.run(
        [probe], cwd=ROOT, input=json.dumps(requests), text=True, stdout=subprocess.PIPE, check=True
    )
    return json.loads(result.stdout)


def maximum(values):
    return float(np.max(np.abs(values)))


def differences(actual, reference):
    return {key: maximum(np.asarray(actual[key]) - reference[key]) for key in ("energy", "force", "virial")}


def check_points(probe, points):
    models = [case_input(name)["model"] for name in CASES]
    results = evaluate(probe, models)
    assert len(results) == len(CASES)
    for name, result in zip(CASES, results):
        expected = points[name]
        np.testing.assert_allclose(result["position_nm"], expected["position_nm"], atol=1e-14, rtol=0)
        errors = differences(result, expected)
        print(name, "maximum absolute errors", errors, flush=True)
        # Absolute limits in kJ/mol, kJ/mol/nm and kJ/mol. Include the Coulomb
        # constant mismatch and real-space cubic interpolation of the derivative.
        for field, tolerance in (("energy", 1e-6), ("force", 2e-5), ("virial", 1e-5)):
            np.testing.assert_allclose(
                result[field], expected[field], atol=tolerance, rtol=0, err_msg=f"{name} {field}"
            )


def trajectory(exe, case, work):
    path = work / "input.json"
    path.write_text(json.dumps(case))
    subprocess.run([exe, "-p", path, "-d", work / "run"], check=True, cwd=ROOT, stdout=subprocess.DEVNULL)
    with h5py.File(work / "run/trajectory_000000.h5") as f:
        mass = json.loads(f.attrs["definition"])["system"]["physical_mass"]
        return {
            "mass": np.asarray(mass)[::3] * ELECTRON_MASS_U,
            "position": f["position"][:].reshape(101, -1, 3) * BOHR_NM,
            "potential": f["potential_energy"][:] * HARTREE_KJ_MOL,
            "total": f["total_energy"][:] * HARTREE_KJ_MOL,
            "force": -f["gradient"][:].reshape(101, -1, 3) * HARTREE_KJ_MOL / BOHR_NM,
        }


def compare_trajectory(actual, reference):
    np.testing.assert_allclose(actual["mass"], reference["mass"], atol=1e-12, rtol=0)
    return {key: maximum(actual[key] - reference[key]) for key in ("position", "potential", "total", "force")}


def live(probe, exe, output):
    from openmm_diagnostics import chain_mixing_error, electrostatic_errors, reference, single_point

    output.mkdir()
    points = {}
    for name in CASES:
        points[name] = single_point(name)
    (output / "points.json").write_text(json.dumps(points, indent=2) + "\n")
    check_points(probe, points)
    report = {}
    for name in CASES:
        case = case_input(name)
        models = [dict(case["model"], ewald_kmax=k) for k in (10, 12, 14, 16)]
        rows = evaluate(probe, models)
        scan = {m["ewald_kmax"]: differences(r, points[name]) for r, m in zip(rows, models)}
        with tempfile.TemporaryDirectory() as work:
            actual = trajectory(exe, case, Path(work))
        ref = reference(name)
        matched = compare_trajectory(actual, ref)
        # Numerical controls use the same step and masses. Only the diagnostic
        # conversion of the OpenMM forces into velocity increments changes.
        control = compare_trajectory(actual, reference(name, codata_units=True))
        delta = actual["potential"] - ref["potential"]
        # Re-evaluate OpenMM geometries, avoiding the feedback of earlier position differences.
        snapshots = evaluate(probe, [case["model"]] * 101, ref["position"])
        same_x = maximum(np.array([p["force"] for p in snapshots]) - ref["force"].reshape(101, -1))
        coulomb, hermite = electrostatic_errors(name)
        mixing = chain_mixing_error() if name == "periodic_chain5" else (0.0, 0.0, 0.0)
        predicted = {}
        for i, field in enumerate(("energy", "force", "virial")):
            error = np.asarray(snapshots[0][field]) - points[name][field]
            residual = error - coulomb[i] - hermite[i] - mixing[i]
            # Energy contributions retain their signs. Vector and tensor entries
            # are component maxima taken after subtracting the predicted errors.
            reduce_field = float if field == "energy" else maximum
            predicted[field] = {
                "coulomb": reduce_field(coulomb[i]),
                "hermite": reduce_field(hermite[i]),
                "mixing": reduce_field(mixing[i]),
                "residual": reduce_field(residual),
            }
        report[name] = dict(
            kmax=scan,
            trajectory=matched,
            codata_units=control,
            force_at_same_positions=same_x,
            single_point_contributions=predicted,
            initial_energy=float(delta[0]),
            variation=maximum(delta - delta[0]),
        )
        print(name, "trajectory errors", matched, flush=True)
    (output / "errors.json").write_text(json.dumps(report, indent=2) + "\n")
    for name, record in report.items():
        for field, values in record["single_point_contributions"].items():
            if abs(values["residual"]) > 1e-8:
                raise AssertionError(f"{name} unexplained {field} discrepancy: {values}")
        for key, limit in (("position", 1e-8), ("potential", 1e-6), ("total", 1e-6)):
            if record["trajectory"][key] > limit:
                raise AssertionError(f"{name} exceeded {key} tolerance")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("--live", type=Path, metavar="PSIPIMD")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.live:
        if not args.output:
            parser.error("supply a new --output directory")
        live(args.probe.resolve(), args.live.resolve(), args.output)
    else:
        check_points(args.probe.resolve(), json.loads((DATA / "points.json").read_text()))
