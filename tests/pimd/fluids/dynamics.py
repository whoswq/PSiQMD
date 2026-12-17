"""Exercise the structured examples through psipimd and inspect pressure at the recorded stages."""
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


def example(name):
    return json.loads((npt.GUIDE / "fluids" / (name + ".json")).read_text())


def check_pressure(path):
    with h5py.File(path / npt.TRAJECTORY) as f:
        d = json.loads(f.attrs["definition"])
        for key in f:
            assert np.isfinite(f[key][:]).all(), key
        volume = f["pressure_volume"][:]
        model = d["model"]
        n = len(d["system"]["physical_mass"]) // 3
        if model["type"] == "sg":
            c = -2 * np.pi * n**2 * 12.14 / (3 * 16**3)
        elif "water" in model or model.get("hard_cutoff"):
            if "water" in model:
                sites = n // 3
                eps, sigma = model["water"]["epsilon_OO"], model["water"]["sigma_OO"]
            else:
                sites, eps, sigma = n, model["epsilon"], model["sigma"]
            s = sigma / model["r_cutoff"]
            c = 8 * np.pi * sites**2 * eps * sigma**3 * (s**9 - s**3) / 3
        else:
            c = 0
        key = "pressure_cutoff_correction"
        if c:
            assert d["stages"][key] == "last_piston_kick"
            assert_allclose(model["cutoff_pressure_coefficient"], c, rtol=5e-15)
            force_volume = np.linalg.det(f["force_cell"][:].reshape(-1, 3, 3))
            if d["solver"]["integrator"] == "OCDAB":
                # The second force follows the pressure kick and has a different cell.
                force_volume = np.r_[volume[0], volume[:-1]]
            correction = c / force_volume / volume
            assert_allclose(f[key][:], correction, rtol=1e-14)
        else:
            assert key not in f
            correction = np.zeros_like(volume)
        if d["barostat"]["pin_type"] == "kT":
            rows = slice(None)
            flux = np.eye(3) * n * d["thermostat"]["temperature"]
        else:
            rows = slice(0, 1)
            p = f["momentum"][0].reshape(-1, 3)
            flux = p.T @ (p / np.reshape(d["system"]["physical_mass"], (-1, 3)))
        tensor = (flux - f["pressure_virial"][rows].reshape(-1, 3, 3)) / volume[rows, None, None]
        tensor += correction[rows, None, None] * np.eye(3)
        assert_allclose(f["pressure"][rows], np.trace(tensor, axis1=1, axis2=2)/3, atol=1e-17, rtol=1e-12)
        if "pressure_tensor" in f:
            assert_allclose(f["pressure_tensor"][rows].reshape(-1, 3, 3), tensor, atol=1e-17, rtol=1e-12)


def water_isotopes(root):
    masses = [15.99491461957, 2.01410177812, 2.01410177812, 15.99491461957, 1.00782503223, 1.00782503223]
    for name in ("spcfw", "qtip4pf"):
        case = example(name)
        case["system"]["isotope_file"] = str(npt.GUIDE / "fluids/isotopes.txt")
        target = root / (name + "-file")
        npt.run(case, target)
        with h5py.File(target / npt.TRAJECTORY) as f, h5py.File(root / name / npt.TRAJECTORY) as ref:
            system = json.loads(f.attrs["definition"])["system"]
            original = json.loads(ref.attrs["definition"])["system"]
            assert_array_equal(system["physical_mass"], np.repeat(masses, 3) / 0.0005485799090441)
            assert original["physical_mass"] != system["physical_mass"]
            assert original["atom_types"] == system["atom_types"] == ["O", "H", "H"] * 2
            assert original["bonds"] == system["bonds"]
            assert_array_equal(f["potential_energy"][0], ref["potential_energy"][0])
        case["system"] = {"reader": case["model"]["type"], "isotopes": ["16O", "2H", "2H", "16O", "1H", "1H"]}
        npt.run(case, root / (name + "-array"))
        npt.compare_runs(target, root / (name + "-array"))


def serial(root):
    for name in ("lj", "sg", "liquidne", "spcfw", "qspcfw", "qtip4pf"):
        case = example(name)
        npt.run(case, root / name)
        check_pressure(root / name)
        for method in ("BAOAB", "velocity_verlet"):
            fixed = npt.fixed_case(case, method)
            target = root / (name + method)
            npt.run(fixed, target)
            with h5py.File(target / npt.TRAJECTORY) as f:
                assert np.isfinite(f["total_energy"][:]).all()
                assert "pressure_cutoff_correction" not in f
    water_isotopes(root)
    for name in ("lj", "sg"):
        case = example(name)
        case["system"]["isotope_file"] = str(npt.GUIDE / "fluids/isotopes.txt")
        npt.run(case, root / (name + "-isotopes"), error="requires model atom labels")
    for name in ("md1d", "oho", "cosine"):
        npt.run(example(name), root / name)
    for name in ("lj", "qtip4pf"):
        case = example(name)
        if name == "lj":
            case["model"]["hard_cutoff"] = True
        elif npt.PME:
            npt.mesh(case, 1)
        case["barostat"].update(constraint="Diag", pin_type="kT")
        case["barostat"].pop("measure")
        case["solver"]["integrator"] = "OCDAB"
        path = root / (name + "-split")
        npt.run(case, path)
        check_pressure(path)
        for file in (npt.CHECKPOINT, npt.TRAJECTORY):
            target = root / (name + "-" + file)
            data = npt.restart(case, path / file, restore=file == npt.CHECKPOINT)
            npt.run(data, target)
            check_pressure(target)
            with h5py.File(path / npt.TRAJECTORY) as a, h5py.File(target / npt.TRAJECTORY) as b:
                for key in ("position", "momentum", "cell", "piston_momentum"):
                    assert_array_equal(a[key][-1], b[key][0])
                # Fresh step zero uses the imported cell and recomputed derivatives.
                assert_allclose(a["gradient"][-1], b["gradient"][0], atol=1e-12, rtol=1e-12)
                assert_allclose(a["virial"][-1], b["pressure_virial"][0], atol=1e-12, rtol=1e-12)


def parallel(root):
    for name in ("sg", "qtip4pf"):
        case = example(name)
        case["control"].update(ntraj=5, nstep=3)
        if name == "qtip4pf" and npt.PME:
            npt.mesh(case, 1)
        source = root / name
        npt.run(case, source)
        for mode in ("traj_para", "calc_para", "hybrid_para"):
            target = root / (name + mode)
            npt.run(case, target, mode)
            for i in range(5):
                npt.compare_runs(source, target, i)
        for mode in ("no_para", "calc_para"):
            npt.run(npt.restart(case, source), root / (name + "-restart-" + mode), mode)
        for i in range(5):
            npt.compare_runs(root / (name + "-restart-no_para"), root / (name + "-restart-calc_para"), i)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        (parallel if len(npt.ARGS) > 3 else serial)(Path(directory))
