"""Check external potentials from structured input through the saved trajectory."""
from copy import deepcopy
import json
import os
from pathlib import Path
import sys
import tempfile

import h5py
import numpy as np

sys.dont_write_bytecode = True
BACKEND = sys.argv.pop(1)
TESTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TESTS / "md"))
from npt import ARGS, CHECKPOINT, GUIDE, TRAJECTORY, restart, run

MPI = len(ARGS) > 3


def case(model, periodic=False, beads=4):
    example = "qspcfw-pimd-npt" if periodic else "water-pimd"
    data = json.loads((GUIDE / (example + ".json")).read_text())
    data["model"] = model
    data["system"] = {"reader": model["type"]}
    data["solver"].update(nbead=beads, dt="0.01 fs", ppi_estimator_mode="off")
    data["control"].update(nstep=1)
    data["output"].update(checkpoint_interval=1)
    return data


def classical(model):
    data = json.loads((GUIDE / "water-md.json").read_text())
    data["model"] = model
    data["system"] = {"reader": model["type"]}
    data["control"].update(ntraj=1, nstep=1, sample_interval=1)
    data["output"].update(frame_interval=1, checkpoint_interval=1)
    data["solver"].update(dt="0.01 fs")
    return data


def compare(first, second):
    names = {path.name for path in first.glob("*.h5")}
    assert {TRAJECTORY, CHECKPOINT} <= names == {path.name for path in second.glob("*.h5")}
    for name in names:
        with h5py.File(first / name) as a, h5py.File(second / name) as b:
            assert set(a) == set(b)
            for key in a:
                np.testing.assert_array_equal(a[key][:], b[key][:], err_msg=key)


def batches(root, data, name, mode="no_para"):
    log = root / (name + "_calls")
    log.mkdir()
    data["model"]["log"] = str(log)
    run(data, root / name, mode)
    return sorted([int(n) for n in path.read_text().split()] for path in log.iterdir())


def python(root):
    model = {"type": "BOpyff", "rdim": 6, "pymod_file": str(TESTS / "runtime/batch_force.py"),
             "batch_mode": "#batch", "batch_size": 3}
    data = case(model, beads=7)
    assert batches(root, data, "local") == [[3, 3, 1] * 2]
    if MPI:
        # Seven beads split over four ranks yield three pairs and one singleton.
        assert batches(root, data, "workers", "calc_para") == [[1, 1]] + [[2, 2]] * 3
        compare(root / "local", root / "workers")
        data["solver"]["nbead"] = 2
        assert batches(root, data, "empty", "calc_para") == [[], [], [1, 1], [1, 1]]
        data["solver"]["nbead"] = 7
        restored = restart(data, root / "local" / CHECKPOINT)
        batches(root, restored, "restarted")
        batches(root, restored, "mpi_restart", "calc_para")
        compare(root / "restarted", root / "mpi_restart")
        with h5py.File(root / "local" / CHECKPOINT) as a, h5py.File(root / "mpi_restart" / TRAJECTORY) as b:
            np.testing.assert_array_equal(a["position"][:], b["position"][0])
        continuous = deepcopy(data)
        continuous["control"]["nstep"] = 2
        batches(root, continuous, "continuous")
        with h5py.File(root / "continuous" / CHECKPOINT) as a, h5py.File(root / "mpi_restart" / CHECKPOINT) as b:
            np.testing.assert_array_equal(a["rng_state"][:], b["rng_state"][:])
            # A checkpoint import converts physical coordinates back to staging.
            for key in ("position", "momentum"):
                np.testing.assert_allclose(a[key][:], b[key][:], rtol=2e-13, atol=2e-13, err_msg=key)
        # Two independent NPT trajectories share four ranks. Each group splits
        # five beads into three and two while broadcasting one changing cell.
        pressure = case(dict(model, type="NPTpyff", batch_size=2), periodic=True, beads=5)
        pressure["control"]["ntraj"] = 2
        batches(root, pressure, "pressure")
        calls = batches(root, pressure, "hybrid", "hybrid_para")
        assert calls == [[2, 1, 2, 1]] * 2 + [[2, 2]] * 2
        compare(root / "pressure", root / "hybrid")
        data["initialization"]["position"] = [0.] * 36 + [123., 0., 0., 0., 0., 0.]
        run(data, root / "failed", "calc_para", "injected batch failure")
        return

    labels = root / "hydrogens.txt"
    labels.write_text("2H 2H\n")
    trial = deepcopy(data)
    trial["system"]["isotope_file"] = str(labels)
    run(trial, root / "no_elements", error="requires model atom labels")
    trial["system"] = {"dimension": 3, "isotope_file": str(labels)}
    run(trial, root / "wrong_mass", error="system masses differ from ForceField_init")
    del model["batch_size"]
    assert batches(root, data, "whole") == [[7, 7]]
    compare(root / "local", root / "whole")
    for label in ("ppi", "ti", "periodic"):
        periodic = label == "periodic"
        model = dict(model, type="NPTpyff" if periodic else "BOpyff", batch_size=3)
        trial = case(model, periodic, 7)
        if label == "ppi":
            trial["solver"]["ppi_estimator_mode"] = "full"
        if label == "ti":
            trial["solver"]["action"] = "ti"
            del trial["solver"]["ppi_estimator_mode"]
        trial["control"].update(ntraj=2)
        calls, = batches(root, trial, label)
        assert calls == [3, 3, 1] * (len(calls) // 3)
        assert len(calls) == 12 if periodic else len(calls) > 12
        with h5py.File(root / label / "trajectory_000001.h5") as record:
            x = record["position"][0]
            np.testing.assert_allclose(x, np.tile(1 + np.arange(6)/10, (7, 1)), atol=1e-14)
            np.testing.assert_allclose(record["gradient"][0], 0.01 * x, atol=1e-14)
            if periodic:
                r = x[0].reshape(-1, 3)
                expected = 0.01 * r.T @ r + 2e-5 * 18**2 * np.eye(3)
                np.testing.assert_allclose(record["virial"][0].reshape(3, 3), expected, atol=1e-13)
        scalar = deepcopy(trial)
        scalar["model"]["batch_mode"] = "#none"
        del scalar["model"]["batch_size"]
        batches(root, scalar, label + "_scalar")
        compare(root / label, root / (label + "_scalar"))

    md = classical(dict(model, type="BOpyff"))
    md["control"].update(ntraj=2)
    assert batches(root, md, "md") == [[1, 1, 1, 1]]
    with h5py.File(root / "md/trajectory_000001.h5") as record:
        np.testing.assert_array_equal(record["position"][0].reshape(-1), 1 + np.arange(6)/10)


def qm(root):
    fixture = TESTS / "qm/fixtures"
    os.environ["PSND_PYTHON"] = str(fixture)
    model = {"type": "on-the-fly-QM", "input_folder": str(fixture / "init")}
    data = case(model, beads=3)
    data["solver"]["ppi_estimator_mode"] = "full"
    run(data, root / "local")
    if MPI:
        run(data, root / "workers", "calc_para")
        compare(root / "local", root / "workers")
        os.environ["TEST_QM_BAD_BEAD"] = "bead_2"
        run(data, root / "worker_fail", "calc_para", "status 19")
        return
    paths = list((root / "local/qm").rglob("interface.ds"))
    assert {p.parents[1].name for p in paths} == {"path", "measurement"}
    assert len(paths) == 6
    with h5py.File(root / "local" / TRAJECTORY) as record:
        np.testing.assert_allclose(record["gradient"][:], record["position"][:], atol=1e-13)
    md = classical(model)
    md["control"]["ntraj"] = 2
    labels = root / "hydrogen.txt"
    labels.write_text("2H\n")
    md["system"]["isotope_file"] = str(labels)
    run(md, root / "md")
    with h5py.File(root / "md" / TRAJECTORY) as record:
        masses = json.loads(record.attrs["definition"])["system"]["physical_mass"]
        assert masses == [2.01410177812 / 0.0005485799090441] * 3
    paths = list((root / "md/qm").rglob("interface.ds"))
    assert {path.parents[3].name for path in paths} == {"trajectory_0", "trajectory_1"}
    bad = case(model, True)
    run(bad, root / "pressure", error="requires a compatible periodic")


def native(root):
    if BACKEND == "mbx":
        model = {"type": "mbx", "input_nrg": str(TESTS / "mbx/mbx_two_water.nrg"),
                 "input_mbx": str(TESTS / "mbx/mbx.json")}
        vacuum = dict(model, input_mbx=str(TESTS / "mbx/vacuum.json"))
        run(classical(vacuum), root / "vacuum")
        run(case(vacuum, True), root / "bad", error="requires a compatible periodic")
    else:
        # The synthetic H-O basis exercises the full solver even without an external water fit.
        path = os.environ.get("PSIQMD_PACE_WATER_MODEL") or str(TESTS / "pace/probe.yace")
        model = {"type": "water_pace", "potential_file": path, "input_xyz": str(TESTS / "pace/water.xyz")}
    run(classical(model), root / "md")
    data = case(model, True, 2)
    # MBX follows the real NRG sites. The PACE fixture starts with H, O, H.
    labels = root / "isotopes.txt"
    labels.write_text(("16O 2H 2H" if BACKEND == "mbx" else "2H 16O 2H") + "\n16O 1H 1H\n")
    data["system"]["isotope_file"] = str(labels)
    run(data, root / "npt")
    with h5py.File(root / "npt" / TRAJECTORY) as record, h5py.File(root / "md" / TRAJECTORY) as md:
        system = json.loads(record.attrs["definition"])["system"]
        original = json.loads(md.attrs["definition"])["system"]
        assert system["atom_types"] == original["atom_types"] and system["bonds"] == original["bonds"]
        assert system["physical_mass"][6:9] == [2.01410177812 / 0.0005485799090441] * 3
        assert record.attrs["valid_frame_count"] == 2
        for name in ("pressure", "virial", "gradient", "volume"):
            assert np.isfinite(record[name][:]).all()
        np.testing.assert_allclose(record["gradient"][0, 0], md["gradient"][0].ravel(), atol=1e-10)


with tempfile.TemporaryDirectory() as directory:
    {"python": python, "qm": qm, "mbx": native, "pace": native}[BACKEND](Path(directory))
