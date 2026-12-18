"""Run the 256-water CUDA example with a scalar reference, variable cell and restart."""

import argparse
import copy
import json
from pathlib import Path
import subprocess
import tempfile

import h5py
import numpy as np


def run(executable, root, name, settings, invalid=False):
    path = root / (name + ".json")
    path.write_text(json.dumps(settings))
    result = subprocess.run(
        [executable, "-p", path, "-d", root / name, "-para_flag=no_para"],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False,
    )
    if invalid:
        assert result.returncode and "compatible periodic 3D model" in result.stdout, result.stdout
        assert not (root / name / "checkpoint_000000.h5").exists()
        return
    assert not result.returncode and "PIMD completed." in result.stdout, result.stdout


def read(path, steps):
    with h5py.File(path / "trajectory_000000.h5") as f, \
          h5py.File(path / "checkpoint_000000.h5") as checkpoint:
        assert f.attrs["valid_sample_count"] == steps + 1
        assert f.attrs["valid_frame_count"] == steps // 10 + 1
        assert f.attrs["last_frame_step"] == checkpoint.attrs["step"] == steps
        for record in (f, checkpoint):
            for dataset in record.values():
                if dataset.dtype.kind == "f":
                    assert np.isfinite(dataset[:]).all(), (path, dataset.name)
        data = {k: f[k][:] for k in ("position", "gradient", "momentum", "cell", "virial",
                                     "pressure", "pressure_virial", "piston_momentum", "volume", "potential_energy")}
        if "pressure_tensor" in f:
            data["pressure_tensor"] = f["pressure_tensor"][:]
        np.testing.assert_allclose(np.linalg.det(data["cell"].reshape(-1, 3, 3)), data["volume"])
        assert np.ptp(data["volume"]) > 0
        return data, checkpoint["rng_state"][:]


def compare(reference, candidate, offset=0):
    expected, rng = reference
    actual, restored = candidate
    np.testing.assert_array_equal(rng, restored)
    for key, values in actual.items():
        start = offset // 10 if key in ("position", "gradient", "momentum") else offset
        # A checkpoint import recomputes the initial pressure at the imported state.
        skip = int(offset > 0 and key in ("pressure", "pressure_virial"))
        difference = expected[key][start + skip:] - values[skip:]
        print(key, np.max(np.abs(difference)))
        tolerance = 1.e-13 if key in ("pressure", "pressure_tensor") else 1.e-9
        np.testing.assert_allclose(difference, 0, atol=tolerance, err_msg=key)


def exercise(executable, root, example):
    settings = json.loads((example / "npt.json").read_text())
    for key in ("input_nrg", "input_mbx"):
        settings["model"][key] = str(example / settings["model"][key])
    run(executable, root, "batch", settings)
    batch = read(root / "batch", 40)
    scalar = copy.deepcopy(settings)
    scalar["model"]["batch_size"] = 0
    run(executable, root, "scalar", scalar)
    compare(read(root / "scalar", 40), batch)

    diagonal = copy.deepcopy(settings)
    diagonal["barostat"].update(type="flexible", constraint="Diag")
    run(executable, root, "diag", diagonal)
    diag = read(root / "diag", 40)
    assert "pressure_tensor" in diag[0]
    assert np.ptp(diag[0]["cell"][-1, [0, 4, 8]]) > 0
    diagonal["model"]["batch_size"] = 0
    run(executable, root, "diag_scalar", diagonal)
    compare(read(root / "diag_scalar", 40), diag)
    diagonal["model"]["batch_size"] = 8
    diagonal["barostat"]["constraint"] = "Upper"
    run(executable, root, "invalid", diagonal, invalid=True)

    settings["control"]["nstep"] = 20
    settings["output"]["checkpoint_interval"] = 20
    run(executable, root, "first", settings)
    read(root / "first", 20)
    del settings["initialization"]
    settings["restart"] = {"file": str(root / "first/checkpoint_000000.h5"), "restore_rng": True}
    run(executable, root, "second", settings)
    compare(batch, read(root / "second", 20), offset=20)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("psipimd", type=Path)
    parser.add_argument("example", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        exercise(args.psipimd.resolve(), Path(work), args.example.resolve())
