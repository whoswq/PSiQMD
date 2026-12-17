"""Decode v5 files independently and compare fresh starts across MPI layouts."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import tempfile

import h5py
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "md"))
import npt
from npt import CHECKPOINT, TRAJECTORY, run, restart

PPI = {"force_contraction", "force_contraction_drv", "force_contraction_hess", "hess_contraction"}
SC = {"sc_grad_energy", "sc_grad_virial", "sc_grad_hess_contraction", "sc_hess_contraction"}


def example(name):
    case = json.loads((npt.GUIDE / (name + ".json")).read_text())
    case["control"].update(nstep=4, sample_interval=1, ntraj=1)
    case["output"].update(frame_interval=1, checkpoint_interval=4)
    return case


def verify(path, beads, fields):
    with h5py.File(path / TRAJECTORY) as f, h5py.File(path / CHECKPOINT) as cp:
        d = json.loads(f.attrs["definition"])
        assert f.attrs["format_version"] == cp.attrs["format_version"] == 5
        assert f.attrs["valid_sample_count"] == f.attrs["valid_frame_count"] == 5
        assert_array_equal(f["sample_step"][:], np.arange(5))
        assert set(f) & (PPI | SC) == fields
        assert set(d["estimators"]) <= set(f)
        for key in f:
            assert np.isfinite(f[key][:]).all(), key
        for key in ("position", "momentum"):
            assert f[key].shape == (5, beads, len(d["system"]["physical_mass"]))
            assert_array_equal(f[key][-1], cp[key][:])
        if "barostat" in d:
            assert {"pressure", "volume", "pressure_virial", "force_cell"} <= set(d["estimators"])
            assert_allclose(np.linalg.det(f["cell"][:].reshape(-1, 3, 3)), f["volume"][:], rtol=1e-13)
            for key in ("cell", "piston_momentum"):
                assert_array_equal(f[key][-1], cp[key][:])
        if fields & PPI:
            mass = np.array(d["system"]["physical_mass"])
            c = (d["beta"] / beads)**3 / 24 * (f["gradient"][:]**2 / mass).sum(axis=(1, 2))
            assert_allclose(f["force_contraction"][:], c, rtol=1e-12)
            assert_array_equal(f["gradient"][:], f["sampling_gradient"][:])


def same_endpoint(first, second):
    with h5py.File(first / CHECKPOINT) as a, h5py.File(second / CHECKPOINT) as b:
        for key in a:
            assert_array_equal(a[key][:], b[key][:], err_msg=key)


def verify_sg_pressure_fields(md, pimd):
    # The isotropic SG runs share the NPT layout even though their sample counts differ.
    required = ["pressure", "volume", "cell", "piston_momentum", "virial", "force_cell",
                "pressure_volume", "pressure_virial", "pressure_cutoff_correction"]
    for f in (md, pimd):
        columns = json.loads(f.attrs["definition"])["estimators"]
        assert [key for key in columns if key in required] == required
        assert "pressure_tensor" not in f
    for key in required + ["force_stage", "pressure_stage", "pressure_force_stage"]:
        assert md[key].shape[1:] == pimd[key].shape[1:], key
        assert md[key].dtype == pimd[key].dtype, key


def imports(root):
    base = example("water-pimd")
    run(base, root / "base")
    verify(root / "base", 4, PPI)
    scheduled = deepcopy(base)
    scheduled["thermostat"]["interval"] = 2
    run(scheduled, root / "scheduled")
    with h5py.File(root / "scheduled" / TRAJECTORY) as f:
        assert json.loads(f.attrs["definition"])["thermostat"]["interval"] == 2
    scheduled["thermostat"]["interval"] = 0
    run(scheduled, root / "zero-interval", error="thermostat.interval")

    # x=Fq, with q0=x0 and qi=xi-(x0+i*x(i+1))/(i+1).
    F = np.array([[1, 0, 0, 0], [1, 1, .5, 1/3], [1, 0, 1, 2/3], [1, 0, 0, 1]])
    for source in (CHECKPOINT, TRAJECTORY):
        target = root / ("import-" + source)
        case = restart(base, root / "base" / source, restore=source == CHECKPOINT)
        case["solver"].update(representation="primitive", ppi_estimator_mode="off")
        run(case, target)
        with h5py.File(root / "base" / CHECKPOINT) as a, h5py.File(target / TRAJECTORY) as b:
            assert not PPI.intersection(b)
            assert b["sample_step"][0] == 0
            assert_array_equal(a["position"][:], b["position"][0])
            assert_allclose(a["momentum"][:], F.T @ b["momentum"][0], atol=1e-13)
    run(restart(base, root / "base" / TRAJECTORY), root / "no-rng", error="requires a checkpoint")
    mismatch = restart(base, root / "base")
    mismatch["solver"]["nbead"] = 5
    run(mismatch, root / "mismatch", error="bead count")

    high = deepcopy(base)
    high["solver"].update(nbead=6, representation="normal_mode", action="g4t3v", ppi_estimator_mode="off")
    run(high, root / "high")
    verify(root / "high", 6, SC)
    case = restart(base, root / "high")
    case["solver"].update(nbead=6, representation="primitive")
    run(case, root / "converted")
    with h5py.File(root / "high" / CHECKPOINT, "r+") as a, h5py.File(root / "converted" / TRAJECTORY) as b:
        modes = a["normal_basis"][:]
        assert_allclose(modes @ modes.T, np.eye(6), atol=1e-13)
        assert_allclose(modes.T @ a["momentum"][:] / np.sqrt(6), b["momentum"][0], atol=1e-13)
        d = json.loads(a.attrs["definition"])
        d["incoming_links"][0] *= 2
        a.attrs["definition"] = json.dumps(d)
    run(case, root / "corrupt", error="incoming_links")

    for name, version in (("water-md", 3), ("fluids/sg", 4)):
        md = example(name)
        path = root / f"v{version}"
        run(md, path)
        target = root / f"from{version}"
        pimd = deepcopy(md)
        pimd.pop("estimators")
        pimd["solver"].update(method="pimd", nbead=4, representation="staging", action="trotter")
        run(restart(pimd, path), target)
        with h5py.File(path / CHECKPOINT) as a, h5py.File(target / TRAJECTORY) as b:
            assert a.attrs["format_version"] == version
            assert_array_equal(b["position"][0], np.tile(a["position"][:], (4, 1)))
            assert not np.array_equal(b["momentum"][0, 0], a["momentum"][:])
            if version == 4:
                for key in ("cell", "piston_momentum"):
                    assert_array_equal(a[key][:], b[key][0])
                with h5py.File(path / TRAJECTORY) as classical:
                    verify_sg_pressure_fields(classical, b)


def periodic(root):
    water = example("qspcfw-pimd-npt")
    run(water, root / "water")
    verify(root / "water", 4, PPI)
    for key in (CHECKPOINT, TRAJECTORY):
        run(restart(water, root / "water" / key, restore=key == CHECKPOINT), root / key)
        with h5py.File(root / "water" / CHECKPOINT) as a, h5py.File(root / key / TRAJECTORY) as b:
            for field in ("cell", "piston_momentum", "momentum", "position"):
                assert_allclose(a[field][:], b[field][0], atol=1e-13)
    if npt.PME:
        npt.mesh(water, 1)
        run(water, root / "pme")
        verify(root / "pme", 4, PPI)

    chain = example("generalff-npt")
    chain["model"]["ewald_kmax"] = 5
    chain["estimators"] = ["pressure", "kinetic_energy_centroid_virial"]
    chain["output"]["frame_fields"] = water["output"]["frame_fields"]
    chain["solver"].update(method="pimd", representation="normal_mode", normal_mode_convention="legacy",
                           action="trotter", integrator="GROMACS_vv", nbead=3, ppi_estimator_mode="full")
    run(chain, root / "chain")
    verify(root / "chain", 3, PPI)
    with h5py.File(root / "chain" / TRAJECTORY) as f:
        columns = json.loads(f.attrs["definition"])["estimators"]
        assert columns[:2] == chain["estimators"]
        assert columns[-4:] == ["force_contraction", "force_contraction_drv",
                                "force_contraction_hess", "hess_contraction"]
        assert len(columns) == len(set(columns))
        assert not {"potential_energy", "kinetic_energy_primitive", "kinetic_energy_raw"}.intersection(f)
    chain["solver"]["ppi_estimator_mode"] = "off"
    run(chain, root / "plain")
    same_endpoint(root / "chain", root / "plain")

    gas = example("fluids/sg")
    gas.pop("estimators")
    gas["output"]["frame_fields"].append("sampling_gradient")
    gas["solver"].update(method="pimd", nbead=4, representation="staging", dt="0.1 fs",
                         action="trotter", integrator="OADBC", ppi_estimator_mode="free_energy")
    run(gas, root / "sg")
    verify(root / "sg", 4, {"force_contraction"})
    with h5py.File(root / "sg" / TRAJECTORY) as f:
        assert not np.array_equal(f["force_cell"][-1], f["cell"][-1])
        d = json.loads(f.attrs["definition"])
        impulse = d["model"]["cutoff_pressure_coefficient"] / np.linalg.det(f["force_cell"][:].reshape(-1, 3, 3))
        assert_allclose(f["pressure_cutoff_correction"][:], impulse / f["pressure_volume"][:], rtol=1e-13)
    gas["solver"].update(action="chin4a", ppi_estimator_mode="off", integrator="U_BCOCB")
    run(gas, root / "chin")
    verify(root / "chin", 4, SC)
    gas["control"].update(sample_interval=2, initial_sample=False)
    gas["output"]["frame_interval"] = 2
    run(gas, root / "sparse")
    same_endpoint(root / "chin", root / "sparse")


def invalid(root):
    tests = [
        (False, dict(integrator="OACDB"), "unsupported PIMD NVT"),
        (True, dict(integrator="BCOCB"), "unsupported NPT"),
        (True, dict(representation="primitive"), "requires staging"),
        (True, dict(ppi_estimator_mode="free_energy"), "flexible NPT"),
        (True, dict(action="ti", ppi_estimator_mode="off"), "flexible NPT"),
        (False, dict(action="ti"), "PPI requires trotter"),
        (False, dict(action="chin4a", nbead=3, ppi_estimator_mode="off"), "even nbead"),
        (False, dict(action="g4t3v", ppi_estimator_mode="off"), "divisible by three"),
        (False, dict(action="pair_product"), "unsupported solver.action"),
        (False, dict(ppi_estimator_mode="unknown"), "ppi_estimator_mode"),
    ]
    for i, (pressure, settings, error) in enumerate(tests):
        case = example("qspcfw-pimd-npt" if pressure else "water-pimd")
        case["solver"].update(settings)
        run(case, root / f"bad{i}", error=error)


def parallel(root):
    case = example("qspcfw-pimd-npt")
    case["control"]["ntraj"] = 5
    case["solver"]["nbead"] = 3
    case["system"]["isotopes"] = ["16O", "2H", "2H", "16O", "1H", "1H"]
    run(case, root / "serial")
    # Compare the same masses across the two input forms and all bead/trajectory layouts.
    case["system"] = {"reader": "water_spcfw", "isotope_file": str(npt.GUIDE / "fluids/isotopes.txt")}
    for mode in ("calc_para", "traj_para", "hybrid_para"):
        run(case, root / mode, mode)
        for i in range(5):
            npt.compare_runs(root / "serial", root / mode, i)
    again = restart(case, root / "hybrid_para", steps=3)
    run(again, root / "again")
    again["random"]["seed"] = 999
    run(again, root / "restored", "calc_para")
    for i in range(5):
        npt.compare_runs(root / "again", root / "restored", i)

    chain = example("generalff-npt")
    chain["control"]["ntraj"] = 2
    chain["model"]["ewald_kmax"] = 5
    chain["estimators"] = ["pressure"]
    chain["solver"].update(method="pimd", representation="staging", action="trotter", nbead=5,
                           ppi_estimator_mode="full")
    chain["barostat"].update(type="isotropic")
    for field in ("constraint", "measure"):
        del chain["barostat"][field]
    run(chain, root / "chain")
    run(chain, root / "chain-workers", "calc_para")
    for i in range(2):
        npt.compare_runs(root / "chain", root / "chain-workers", i)

    case = example("water-pimd")
    case["solver"].update(nbead=6, action="g4t3v", ppi_estimator_mode="off")
    run(case, root / "high")
    run(case, root / "distributed", "calc_para")
    npt.compare_runs(root / "high", root / "distributed")
    # Only the noncentral beads on workers overflow during the second PPI probe.
    fail = example("fluids/md1d")
    fail.pop("estimators")
    fail["solver"].update(method="pimd", nbead=3, representation="primitive", action="trotter",
                          ppi_estimator_mode="full", fd_eps2nd=1e110)
    fail["initialization"].update(position=[0, 1, -1], momentum="zero")
    run(fail, root / "failed", "calc_para", error="nonfinite")
    with h5py.File(root / "failed" / TRAJECTORY) as f:
        assert f.attrs["valid_sample_count"] == f.attrs["valid_frame_count"] == 0


with tempfile.TemporaryDirectory() as work:
    if len(npt.ARGS) > 3:
        parallel(Path(work))
    else:
        imports(Path(work))
        periodic(Path(work))
        invalid(Path(work))
