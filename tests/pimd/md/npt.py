"""Run GeneralFF through the executable and independently decode the v4 records."""

from copy import deepcopy
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import h5py
import numpy as np


ALL_SPLITS = sys.argv[1] == "--all-splits"
ARGS = sys.argv[2:] if ALL_SPLITS else sys.argv[1:]
EXE = ARGS[0]
ROOT = Path(ARGS[1])
PME = ARGS[2] == "1"
GUIDE = ROOT / "docs/modules/pimd/doc_guide/examples"
EXAMPLE = json.loads((GUIDE / "generalff-npt.json").read_text())
BOHR_M = 5.29177210544e-11
HARTREE_J = 4.3597447222060e-18
PRESSURE_PA = HARTREE_J / BOHR_M**3
TRAJECTORY = "trajectory_000000.h5"
CHECKPOINT = "checkpoint_000000.h5"


def run(case, directory, mode="no_para", error=None):
    data = deepcopy(case)
    path = directory.with_suffix(".json")
    command = [EXE]
    if mode != "no_para":
        split = ARGS.index("--", 5)
        command = [*ARGS[3:5], "4", *ARGS[5:split], EXE, *ARGS[split + 1:]]
    if mode == "hybrid_para":
        data["parallel"] = {"ranks_per_trajectory": 2}
    path.write_text(json.dumps(data))
    command.extend(["-p", str(path), "-d", str(directory), "-para_flag=" + mode])
    result = subprocess.run(command, cwd=ROOT, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=60)
    completed = "PIMD completed" if data["solver"]["method"] == "pimd" else "Classical MD completed"
    if error:
        assert result.returncode > 0 and error.lower() in result.stdout.lower(), (command, error, result.stdout)
        assert completed not in result.stdout
        assert not list(directory.glob("checkpoint_*.h5*"))
        return
    assert result.returncode == 0 and completed in result.stdout, (command, result.stdout)
    for prefix in ("trajectory", "checkpoint"):
        assert len(list(directory.glob(prefix + "_*.h5"))) == data["control"]["ntraj"]
    assert not list(directory.glob("*.tmp"))


def case_for(method="OADBC", drive="kT", trajectories=1):
    case = deepcopy(EXAMPLE)
    case["solver"]["integrator"] = method
    case["barostat"].update(measure="QR", pin_type=drive)
    case["thermostat"]["interval"] = 2
    case["barostat"]["thermostat"]["interval"] = 3
    case["model"]["ewald_kmax"] = 5
    case["control"].update(ntraj=trajectories, nstep=12)
    return case


def restart(case, source, steps=1, restore=True):
    data = deepcopy(case)
    data.pop("initialization", None)
    data["restart"] = {"file": str(source), "restore_rng": restore}
    data["control"]["nstep"] = steps
    return data


def verify(directory, count, index=0):
    path = directory / f"trajectory_{index:06d}.h5"
    with h5py.File(path) as f, h5py.File(directory / f"checkpoint_{index:06d}.h5") as checkpoint:
        d = json.loads(f.attrs["definition"])
        assert f.attrs["format_version"] == checkpoint.attrs["format_version"] == 4
        assert f.attrs["trajectory_id"] == checkpoint.attrs["trajectory_id"] == index
        assert d["cell_mode"] == "npt" and "dynamics_start_step" not in d
        assert f.attrs["definition"] == checkpoint.attrs["definition"]
        assert f.attrs["valid_sample_count"] == f.attrs["valid_frame_count"] == count + 1
        assert f.attrs["last_sample_step"] == f.attrs["last_frame_step"] == checkpoint.attrs["step"] == count
        assert set(checkpoint) == {"position", "momentum", "cell", "piston_momentum", "rng_state"}
        assert checkpoint["rng_state"].shape == (625,)
        assert "absolute_step" not in checkpoint.attrs and "absolute_step" not in f
        steps = np.arange(count + 1)
        for name in ("sample_step", "frame_step"):
            np.testing.assert_array_equal(f[name][:], steps)
        for name in ("frame_time", "time"):
            np.testing.assert_allclose(f[name][:], steps * d["solver"]["dt"], atol=0)
        for name in f:
            assert np.isfinite(f[name][:]).all(), name
        for name in ("position", "momentum", "cell", "piston_momentum"):
            np.testing.assert_array_equal(f[name][-1], checkpoint[name][:], err_msg=name)
        h = f["cell"][:].reshape(-1, 3, 3)
        np.testing.assert_array_equal(h[0].ravel(), d["cell"])
        np.testing.assert_allclose(np.linalg.det(h), f["volume"][:], rtol=4e-15)
        assert np.all(f["volume"][:] > 0)
        np.testing.assert_allclose(d["barostat"]["pressure"], 1e5 / PRESSURE_PA, rtol=2e-15)
        masses = np.asarray(d["system"]["physical_mass"])
        kinetic = .5 * (f["momentum"][:]**2 / masses).sum(axis=1)
        np.testing.assert_allclose(f["kinetic_energy"][:], kinetic, rtol=2e-15)
        np.testing.assert_array_equal(f["total_energy"][:], f["potential_energy"][:] + f["kinetic_energy"][:])
        assert d["stages"]["potential_energy"] == "last_force" and d["stages"]["kinetic_energy"] == "step_end"
        active = steps > 0
        method = d["solver"]["integrator"]
        forces = 2 if method in ("OCDAB", "ODABC") else 1
        np.testing.assert_array_equal(f["force_stage"][:], forces * active)
        np.testing.assert_array_equal(f["pressure_stage"][:], 2 * active)
        np.testing.assert_array_equal(f["pressure_force_stage"][:], active)
        if method in ("OADBC", "OABDC", "ODABC", "GROMACS_vv"):
            assert np.any(f["force_cell"][1:] != f["cell"][1:])
        else:
            np.testing.assert_array_equal(f["force_cell"][:], f["cell"][:])
        if forces == 2:
            assert np.any(f["pressure_virial"][1:] != f["virial"][1:])
        else:
            np.testing.assert_array_equal(f["pressure_virial"][:], f["virial"][:])
        # These three splits change the cell after the last piston kick.
        final_volume = method not in ("ODABC", "OADBC", "OABDC")
        assert d["stages"]["pressure_at_end_volume"] == final_volume
        source = f["cell"] if final_volume else f["force_cell"]
        np.testing.assert_allclose(f["pressure_volume"][:], np.linalg.det(source[:].reshape(-1, 3, 3)), rtol=4e-15)
        if final_volume:
            np.testing.assert_array_equal(f["pressure_volume"][:], f["volume"][:])
        else:
            assert np.any(f["pressure_volume"][1:] != f["volume"][1:])

        # Reconstruct physical pressure from the stored source virial and volume.
        # For Ek only the fresh initial pressure necessarily uses the saved momenta.
        if d["barostat"]["pin_type"] == "kT":
            rows = slice(None)
            flux = np.eye(3) * (masses.size // 3) * d["thermostat"]["temperature"]
        else:
            rows = slice(0, 1)
            p = f["momentum"][0].reshape(-1, 3)
            flux = p.T @ (p / masses.reshape(-1, 3))
        tensor = (flux - f["pressure_virial"][rows].reshape(-1, 3, 3)) / f["pressure_volume"][rows][:, None, None]
        np.testing.assert_allclose(f["pressure"][rows], np.trace(tensor, axis1=1, axis2=2) / 3, atol=1e-18)
        if d["barostat"]["type"] == "flexible":
            np.testing.assert_allclose(f["pressure_tensor"][rows].reshape(-1, 3, 3), tensor, atol=1e-18)
            np.testing.assert_array_equal(h[:, [1, 2, 2], [0, 0, 1]], 0)
            np.testing.assert_array_equal(f["piston_momentum"][:, [3, 6, 7]], 0)
        else:
            assert "pressure_tensor" not in f and f["piston_momentum"].shape == (count + 1, 1)
            np.testing.assert_allclose(h / h[:, :1, :1], np.broadcast_to(h[0] / h[0, 0, 0], h.shape), atol=1e-14)


def compare_runs(first, second, index=0):
    for kind in ("trajectory", "checkpoint"):
        file = f"{kind}_{index:06d}.h5"
        with h5py.File(first / file) as a, h5py.File(second / file) as b:
            assert set(a) == set(b)
            for name in a:
                np.testing.assert_array_equal(a[name][:], b[name][:], err_msg=f"{file} {name}")


def mesh(case, threads):
    case["model"].update(electrostatics_backend="pme", helpme_threads=threads, helpme_grid_a=24,
                         helpme_grid_b=27, helpme_grid_c=30)


def restart_segments(case, root, mpi):
    # Compare two fresh starts from the same saved arrays across different MPI layouts.
    first = deepcopy(case)
    first["control"]["nstep"] = 5
    run(first, root / "first", "hybrid_para" if mpi else "no_para")
    second = restart(case, root / "first", steps=7)
    second["random"]["seed"] = 999
    run(second, root / "second", "calc_para" if mpi else "no_para")
    if mpi:
        run(first, root / "serial-first")
        second["restart"]["file"] = str(root / "serial-first")
        second["random"]["seed"] = 42
        run(second, root / "serial-second")
        run(first, root / "parallel", "traj_para")
    for i in range(case["control"]["ntraj"]):
        verify(root / "first", 5, i)
        verify(root / "second", 7, i)
        fresh_pressure(root / "second", root / "first", index=i)
        if mpi:
            compare_runs(root / "serial-first", root / "first", i)
            compare_runs(root / "serial-first", root / "parallel", i)
            compare_runs(root / "serial-second", root / "second", i)


def restart_layouts(root, mpi):
    trajectories = 5 if mpi else 1
    case = case_for(trajectories=trajectories)
    if PME:
        mesh(case, 1)
    restart_segments(case, root, mpi)

    # Switch from AMBER to GROMACS parameters and a new splitting across the same layouts.
    changed = restart(case, root / "first")
    changed["solver"]["integrator"] = "U_Middle"
    model = changed["model"]
    del model["input_prmtop"], model["input_inpcrd"]
    data = ROOT / "tests/pimd/generalff/data"
    model.update(input_format="gromacs", input_top=str(data / "periodic_chain5.top"),
                 input_gro=str(data / "periodic_chain5.gro"))
    run(changed, root / "switched", "calc_para" if mpi else "no_para")
    for i in range(trajectories):
        fresh_pressure(root / "switched", root / "first", index=i)
        checkpoint = f"checkpoint_{i:06d}.h5"
        with h5py.File(root / "first" / checkpoint) as old, h5py.File(root / "switched" / checkpoint) as new:
            # Both baths are due on the first step of the new run.
            assert np.any(old["rng_state"][:] != new["rng_state"][:])

    # Each imported NVT trajectory freezes its own endpoint, including idle final batches.
    frozen = fixed_case(restart(case, root / "first", steps=2), "BAOAB")
    run(frozen, root / "frozen", "hybrid_para" if mpi else "no_para")
    cells = []
    for i in range(trajectories):
        with h5py.File(root / "first" / f"checkpoint_{i:06d}.h5") as a, \
                h5py.File(root / "frozen" / f"trajectory_{i:06d}.h5") as b:
            assert b.attrs["format_version"] == 4 and "pressure" not in b
            assert json.loads(b.attrs["definition"])["cell_mode"] == "frozen"
            np.testing.assert_array_equal(b["cell"][:], np.tile(a["cell"][:], (3, 1)))
            np.testing.assert_array_equal(b["momentum"][0], a["momentum"][:])
            cells.append(tuple(a["cell"][:]))
    assert len(set(cells)) == trajectories


def all_splits():
    """Extended MPI comparison, with one backend selected by the command line."""
    for method in ("OABCD", "OACDB", "OCDAB", "ODABC", "OADBC", "OABDC", "U_Middle",
                   "GROMACS_vv", "GROMACS_vv_avek"):
        for mode in ("Iso", "Diag", "MTK", "QR"):
            for drive in ("Ek", "kT"):
                case = case_for(method, drive, 5)
                if PME:
                    mesh(case, 2)
                barostat = case["barostat"]
                if mode == "Iso":
                    barostat["type"] = "isotropic"
                    del barostat["measure"], barostat["constraint"]
                    case["initialization"]["cell"] = [38, 1, .25, .1, 38, -.2, .05, .1, 38]
                elif mode == "Diag":
                    barostat["constraint"] = "Diag"
                    del barostat["measure"]
                else:
                    barostat["measure"] = mode
                    case["initialization"]["cell"] = [38, 2, -1, 0, 40, 1.25, 0, 0, 38]
                print(method, mode, drive, case["model"]["electrostatics_backend"], flush=True)
                with tempfile.TemporaryDirectory() as directory:
                    restart_segments(case, Path(directory), True)


def fixed_case(case, method):
    data = deepcopy(case)
    data.pop("barostat")
    data["solver"]["integrator"] = method
    data["estimators"] = ["potential_energy", "kinetic_energy", "total_energy"]
    if method in ("BAOAB", "OBABO"):
        data["thermostat"].pop("interval")
    else:
        data.pop("thermostat")
        if "initialization" in data:
            data["initialization"]["momentum"] = "zero"
    return data


def fresh_pressure(directory, source, index=0):
    """All restarts evaluate the imported endpoint at local step zero."""
    path = source / f"checkpoint_{index:06d}.h5" if source.is_dir() else source
    with h5py.File(directory / f"trajectory_{index:06d}.h5") as f, h5py.File(path) as saved:
        for field in ("position", "momentum", "cell"):
            np.testing.assert_array_equal(f[field][0], saved[field][:])
        piston = saved["piston_momentum"][:] if "piston_momentum" in saved else 0
        np.testing.assert_array_equal(f["piston_momentum"][0], piston)
        np.testing.assert_array_equal(f["force_cell"][0], f["cell"][0])
        np.testing.assert_array_equal(f["pressure_virial"][0], f["virial"][0])
        assert f["pressure_volume"][0] == f["volume"][0]
        for field in ("sample_step", "time", "force_stage", "pressure_stage", "pressure_force_stage"):
            assert f[field][0] == 0


def fixed_source_extra_piston(root):
    # Both v3 sources describe the same endpoint. Extra fields cannot start a piston.
    case = case_for()
    case["control"]["nstep"] = 1
    run(fixed_case(case, "BAOAB"), root / "v3")
    for source, name in ((CHECKPOINT, "v3-checkpoint"), (TRAJECTORY, "v3-frame")):
        path = root / "v3" / source
        with h5py.File(path, "r+") as f:
            assert f.attrs["format_version"] == 3
            piston = np.zeros(9)
            piston[0] = 2.5
            f["piston_momentum"] = piston if source == CHECKPOINT else np.tile(piston, (2, 1))
        run(restart(case, path, restore=False), root / name)
        with h5py.File(root / name / TRAJECTORY) as f:
            np.testing.assert_array_equal(f["piston_momentum"][0], 0)
    compare_runs(root / "v3-checkpoint", root / "v3-frame")


def cross_ensemble(root):
    case = case_for()
    case["control"]["nstep"] = 5
    # Last valid frame is step four, last valid sample is step five.
    case["output"]["frame_interval"] = 2
    run(case, root / "pressure")
    for method in ("velocity_verlet", "BAOAB", "OBABO"):
        fixed = fixed_case(case, method)
        destination = root / method
        run(fixed, destination)
        with h5py.File(destination / CHECKPOINT) as f:
            assert f.attrs["format_version"] == 3 and "cell" not in f
            cell = json.loads(f.attrs["definition"])["cell"]
        imported = root / ("added-" + method)
        run(restart(case, destination), imported)
        with h5py.File(imported / TRAJECTORY) as f, h5py.File(destination / CHECKPOINT) as old:
            np.testing.assert_array_equal(f["cell"][0], cell)
            np.testing.assert_array_equal(f["position"][0], old["position"][:])
            np.testing.assert_array_equal(f["momentum"][0], old["momentum"][:])
            np.testing.assert_array_equal(f["piston_momentum"][0], 0)
            assert f["force_stage"][0] == 0
        frozen = root / ("frozen-" + method)
        run(restart(fixed, root / "pressure" / TRAJECTORY, restore=False), frozen)
        with h5py.File(root / "pressure" / TRAJECTORY) as old, h5py.File(frozen / TRAJECTORY) as f:
            assert old["frame_step"][-1] == 4 and old["sample_step"][-1] == 5
            assert np.any(old["cell"][4] != old["force_cell"][4])
            assert np.any(old["cell"][4] != old["cell"][5])
            np.testing.assert_array_equal(f["cell"][:], np.tile(old["cell"][4], (2, 1)))
            np.testing.assert_array_equal(f["position"][0], old["position"][-1])
            assert "piston_momentum" not in f
        again = root / ("frozen-again-" + method)
        run(restart(fixed, frozen), again)
        with h5py.File(frozen / CHECKPOINT) as old, h5py.File(again / CHECKPOINT) as saved:
            np.testing.assert_array_equal(saved["cell"][:], old["cell"][:])
            assert saved.attrs["format_version"] == 4
        thaw = root / ("thaw-" + method)
        run(restart(case, again), thaw)
        fresh_pressure(thaw, again)

    # Read the live piston from the sample corresponding to the selected frame.
    frame = restart(case, root / "pressure" / TRAJECTORY, restore=False)
    frame["solver"]["integrator"] = "U_Middle"
    run(frame, root / "from-frame")
    with h5py.File(root / "pressure" / TRAJECTORY) as old, h5py.File(root / "from-frame" / TRAJECTORY) as f:
        assert np.any(old["piston_momentum"][4] != old["piston_momentum"][5])
        for field in ("cell", "piston_momentum"):
            np.testing.assert_array_equal(f[field][0], old[field][4])
        np.testing.assert_array_equal(f["momentum"][0], old["momentum"][-1])
        np.testing.assert_array_equal(f["force_cell"][0], f["cell"][0])
        assert f["force_stage"][0] == f["pressure_stage"][0] == 0

    # The same physical arrays may be used with new simulation parameters.
    changed = restart(case, root / "pressure")
    changed["solver"].update(integrator="U_Middle", dt="0.125 fs")
    changed["thermostat"]["temperature"] = "320 K"
    changed["barostat"].update(measure="MTK", pin_type="Ek")
    changed["barostat"]["mass"] *= 2
    changed["barostat"]["thermostat"]["interval"] = 1
    changed["model"]["ewald_kmax"] += 1
    run(changed, root / "changed")
    fresh_pressure(root / "changed", root / "pressure")

    # A scalar piston cannot receive nine entries.
    changed["barostat"]["type"] = "isotropic"
    del changed["barostat"]["measure"], changed["barostat"]["constraint"]
    run(changed, root / "wrong-width", error="piston_momentum")

    # Both flexible modes store nine entries, but the active components differ.
    diag = case_for()
    diag["barostat"]["constraint"] = "Diag"
    del diag["barostat"]["measure"]
    run(diag, root / "diagonal")
    run(restart(case, root / "diagonal"), root / "to-upper")
    fresh_pressure(root / "to-upper", root / "diagonal")

    if PME:
        changed = restart(case, root / "pressure")
        mesh(changed, 1)
        run(changed, root / "to-pme")
        fresh_pressure(root / "to-pme", root / "pressure")
        run(restart(case, root / "to-pme"), root / "to-ewald")
        fresh_pressure(root / "to-ewald", root / "to-pme")

    # Only the random stream differs. At local step zero both initial samples agree.
    new_rng = restart(case, root / "pressure", steps=3, restore=False)
    new_rng["random"]["seed"] = 98765
    run(new_rng, root / "new-rng")
    run(restart(case, root / "pressure", steps=3), root / "old-rng")
    with h5py.File(root / "new-rng" / TRAJECTORY) as a, h5py.File(root / "old-rng" / TRAJECTORY) as b:
        for key in a:
            np.testing.assert_array_equal(a[key][0], b[key][0], err_msg=key)
        assert a["force_stage"][0] == b["force_stage"][0] == 0
        assert np.any(a["momentum"][-1] != b["momentum"][-1])


def topology_change(root):
    # Even at the same file path a new run always evaluates the selected force field.
    case = case_for()
    case["control"]["nstep"] = 3
    topology = root / "force.prmtop"
    shutil.copyfile(ROOT / case["model"]["input_prmtop"], topology)
    run(case, root / "original")
    case["model"]["input_prmtop"] = str(topology)
    run(restart(case, root / "original"), root / "same")
    fresh_pressure(root / "same", root / "original")
    lines = topology.read_text().splitlines()
    row = lines.index("%FLAG BOND_FORCE_CONSTANT") + 2
    lines[row] = f"{float(lines[row]) * 1.1:16.8E}"
    topology.write_text("\n".join(lines) + "\n")
    run(restart(case, root / "same"), root / "different")
    fresh_pressure(root / "different", root / "same")

    # Evaluate the new force field directly at the same Cartesian state and cell.
    with h5py.File(root / "same" / CHECKPOINT) as saved:
        case["initialization"] = {key: saved[key][:].tolist() for key in ("position", "momentum", "cell")}
    case["control"]["nstep"] = 1
    run(case, root / "direct")
    with h5py.File(root / "different" / TRAJECTORY) as f, h5py.File(root / "direct" / TRAJECTORY) as direct:
        for key in ("potential_energy", "gradient", "virial", "pressure", "pressure_tensor"):
            np.testing.assert_array_equal(f[key][0], direct[key][0], err_msg=key)


def checkpoint_inputs(root):
    case = case_for()
    case["output"]["frame_interval"] = 2
    original = root / "pressure" / CHECKPOINT

    # Older version 4 files can have arbitrary derived records. None is an initial variable.
    old = root / "old-cache.h5"
    shutil.copyfile(original, old)
    with h5py.File(old, "r+") as f:
        for field in ("gradient", "potential_energy", "pressure", "volume", "force_cell", "virial",
                      "pressure_tensor", "pressure_volume", "pressure_virial", "propagation_piston"):
            f[field] = np.full(9, np.nan)
        f["model_dynamics"] = np.frombuffer(b"unused", dtype=np.uint8)
        f.attrs["absolute_step"] = np.iinfo(np.uint64).max
        del f.attrs["definition"]
    run(restart(case, old, steps=3), root / "old-cache")
    compare_runs(root / "old-rng", root / "old-cache")
    with h5py.File(old, "r+") as f:
        del f["rng_state"]
    run(restart(case, old), root / "missing-rng", error="rng_state")
    case["random"]["seed"] = 98765
    run(restart(case, old, steps=3, restore=False), root / "without-rng")
    compare_runs(root / "new-rng", root / "without-rng")

    for field in ("position", "momentum", "piston_momentum", "cell"):
        path = root / f"invalid-{field}.h5"
        shutil.copyfile(original, path)
        with h5py.File(path, "r+") as f:
            f[field][0] = np.nan
        run(restart(case, path), root / f"invalid-{field}", error="nonfinite")


def frame_geometry(root):
    # A frame can leave the old Upper constraint if the target supports the actual cell.
    path = root / "sheared-frame.h5"
    shutil.copyfile(root / "pressure" / TRAJECTORY, path)
    with h5py.File(path, "r+") as f:
        f["cell"][4, 3] = 1
        cell = f["cell"][4]
        del f["volume"]
        del f.attrs["definition"]
    target = restart(case_for(), path, restore=False)
    run(target, root / "bad-frame", error="Upper")
    run(fixed_case(target, "BAOAB"), root / "frozen-frame")
    target["barostat"]["type"] = "isotropic"
    del target["barostat"]["constraint"], target["barostat"]["measure"]
    run(target, root / "wrong-width-frame", error="piston_momentum")
    with h5py.File(path, "r+") as f:
        del f["piston_momentum"]
    run(target, root / "isotropic-frame")
    for directory in ("frozen-frame", "isotropic-frame"):
        with h5py.File(root / directory / TRAJECTORY) as f:
            np.testing.assert_array_equal(f["cell"][0], cell)

    # The selected particle frame is step 4. A cell from step 3 or 5 cannot substitute.
    with h5py.File(path, "r+") as f:
        f.attrs.modify("valid_sample_count", 4)
    run(target, root / "missing-frame-cell", error="missing cell")


def estimator_selection(root):
    case = case_for()
    case["control"]["nstep"] = 1
    case["estimators"] = ["volume", "total_energy", "pressure"]
    run(case, root / "selected")
    with h5py.File(root / "selected" / TRAJECTORY) as f:
        keys = json.loads(f.attrs["definition"])["estimators"]
        assert keys == case["estimators"] + ["cell", "piston_momentum", "virial", "force_cell",
                                             "pressure_volume", "pressure_virial", "pressure_tensor"]
        assert set(keys) <= set(f) and "kinetic_energy" not in f and "potential_energy" not in f
    case["estimators"] = ["pressure", "pressure"]
    run(case, root / "duplicate", error="duplicate estimator")
    case["estimators"] = ["pressure_tensor"]
    case["barostat"]["type"] = "isotropic"
    del case["barostat"]["constraint"], case["barostat"]["measure"]
    run(case, root / "unsupported-tensor", error="unsupported")


def variants(root):
    for method in ("OCDAB", "ODABC", "GROMACS_vv", "GROMACS_vv_avek", "OABCD", "OABDC"):
        case = case_for(method)
        run(case, root / method)
        verify(root / method, 12)
    iso = case_for()
    iso["barostat"]["type"] = "isotropic"
    del iso["barostat"]["constraint"], iso["barostat"]["measure"], iso["solver"]["integrator"]
    iso["initialization"]["cell"] = [38, 1, .25, .1, 38, -.2, .05, .1, 38]
    run(iso, root / "isotropic")
    verify(root / "isotropic", 12)
    with h5py.File(root / "isotropic" / TRAJECTORY) as f:
        assert json.loads(f.attrs["definition"])["solver"]["integrator"] == "OACDB"
    middle = case_for("U_Middle")
    del middle["barostat"]["constraint"], middle["barostat"]["measure"], middle["barostat"]["pin_type"]
    del middle["barostat"]["thermostat"]["interval"], middle["thermostat"]["interval"]
    run(middle, root / "middle")
    middle["solver"]["integrator"] = "U_BCOCB"
    run(middle, root / "alias")
    compare_runs(root / "middle", root / "alias")
    with h5py.File(root / "alias" / TRAJECTORY) as f:
        d = json.loads(f.attrs["definition"])
        assert d["barostat"]["constraint"] == "Upper" and d["barostat"]["measure"] == "MTK"
        assert d["barostat"]["pin_type"] == "Ek" and d["solver"]["integrator"] == "U_Middle"
        assert d["thermostat"]["interval"] == d["barostat"]["thermostat"]["interval"] == 1


def failed_cell(root, mpi):
    # Isotropic contraction exceeds the minimum-image cutoff limit on step one.
    case = case_for("U_Middle")
    case["barostat"].update(pressure=.1, mass=1000000, type="isotropic")
    del case["barostat"]["constraint"], case["barostat"]["measure"]
    run(case, root / "collapse", "calc_para" if mpi else "no_para", "twice r_cutoff")
    with h5py.File(root / "collapse" / TRAJECTORY) as f:
        assert f.attrs["valid_sample_count"] == f.attrs["valid_frame_count"] == 1
        assert f.attrs["last_sample_step"] == f.attrs["last_frame_step"] == 0


def main():
    if ALL_SPLITS:
        all_splits()
        return
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        mpi = len(ARGS) > 3
        restart_layouts(root, mpi)
        failed_cell(root, mpi)
        if not mpi:
            run(EXAMPLE, root / "example")
            verify(root / "example", 100)
            estimator_selection(root)
            variants(root)
            fixed_source_extra_piston(root)
            cross_ensemble(root)
            topology_change(root)
            checkpoint_inputs(root)
            frame_geometry(root)


if __name__ == "__main__":
    main()
