"""Check external potentials from structured input through the saved trajectory."""
import json
import os
from pathlib import Path
import sys
import tempfile

import h5py
import numpy as np

sys.dont_write_bytecode = True
TESTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TESTS / "md"))
from npt import GUIDE, TRAJECTORY, run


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


with tempfile.TemporaryDirectory() as directory:
    root = Path(directory)
    # The synthetic H-O basis exercises the full solver even without an external water fit.
    path = os.environ.get("PSIQMD_PACE_WATER_MODEL") or str(TESTS / "pace/probe.yace")
    model = {"type": "water_pace", "potential_file": path, "input_xyz": str(TESTS / "pace/water.xyz")}
    run(classical(model), root / "md")
    data = case(model, True, 2)
    run(data, root / "npt")
    with h5py.File(root / "npt" / TRAJECTORY) as record, h5py.File(root / "md" / TRAJECTORY) as md:
        assert record.attrs["valid_frame_count"] == 2
        for name in ("pressure", "virial", "gradient", "volume"):
            assert np.isfinite(record[name][:]).all()
        np.testing.assert_allclose(record["gradient"][0, 0], md["gradient"][0].ravel(), atol=1e-10)
