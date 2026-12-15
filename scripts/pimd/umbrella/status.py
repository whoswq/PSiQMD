"""Check native stage outputs and their restart dependencies before reuse."""

from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np

from ..free_energy.project import ProjectWindow, read_project_window
from ..free_energy.samples import validate_trajectory
from .config import Experiment, Stage, read


def _verify_pair(stage: Stage, window: ProjectWindow, index: int):
    directory = stage.directory
    parameters = stage.parameter
    control = parameters["control"]
    initial = control.get("initial_sample", False)
    steps = control["nstep"]
    beads = window.bead_count
    with h5py.File(directory / f"trajectory_{index:06d}.h5") as data, h5py.File(
        directory / f"checkpoint_{index:06d}.h5"
    ) as checkpoint:
        definition = validate_trajectory(data, window, index)
        saved = json.loads(checkpoint.attrs["definition"])
        saved_cell = saved.get("cell")
        if "barostat" in definition:
            # A trajectory header describes the initial cell, a checkpoint its live cell.
            saved["cell"] = definition["cell"]
        if (
            checkpoint.attrs["format_version"] != 5
            or checkpoint.attrs["kind"] != "checkpoint"
            or checkpoint.attrs["trajectory_id"] != index
            or checkpoint.attrs["step"] != steps
            or checkpoint.attrs["units"] != data.attrs["units"]
            or definition["random"]["seed"] != parameters["random"]["seed"]
            or saved != definition
        ):
            raise ValueError(f"inconsistent terminal checkpoint for trajectory {index}")
        shape = (beads, len(definition["system"]["physical_mass"]))
        required = {"position": shape, "momentum": shape, "rng_state": (625,)}
        if "cell" in definition:
            required["cell"] = (9,)
        if "barostat" in definition:
            required["piston_momentum"] = (1,)
        for key, extent in required.items():
            dtype = np.uint32 if key == "rng_state" else np.float64
            if (
                checkpoint[key].shape != extent
                or checkpoint[key].dtype != dtype
                or not np.isfinite(checkpoint[key][:]).all()
            ):
                raise ValueError(f"invalid checkpoint {key} for trajectory {index}")
        words = checkpoint["rng_state"][:]
        if words[-1] > 624 or not np.any(words[:-1]):
            raise ValueError(f"invalid checkpoint stream for trajectory {index}")
        if "cell" in definition and not np.array_equal(checkpoint["cell"][:], saved_cell):
            raise ValueError(f"invalid checkpoint cell for trajectory {index}")
        frame_interval = definition["output"]["frame_interval"]
        frames = steps // frame_interval + initial if frame_interval else 0
        if data.attrs["valid_frame_count"] != frames:
            raise ValueError(f"incomplete Cartesian frames for trajectory {index}")
        if frame_interval:
            for key in definition["output"]["frame_fields"]:
                if data[key].shape != (frames, *shape):
                    raise ValueError(f"incomplete {key} frames for trajectory {index}")
            grid = (np.arange(frames) + (not initial)) * frame_interval
            if not np.array_equal(data["frame_step"][:], grid) or not np.array_equal(
                data["frame_time"][:], grid * definition["solver"]["dt"]
            ):
                raise ValueError(f"invalid frame grid for trajectory {index}")
            if frames and grid[-1] == steps:
                for key in ("position", "momentum"):
                    if key in data and not np.array_equal(data[key][-1], checkpoint[key][:]):
                        raise ValueError(
                            f"terminal {key} differs from checkpoint for trajectory {index}"
                        )
        count = data.attrs["valid_sample_count"]
        for name in definition["estimators"]:
            if data[name].shape[0] != count:
                raise ValueError(f"incomplete {name} series for trajectory {index}")


def verify(stage: Stage):
    window = read_project_window(stage.directory / "input.json")
    if window.parameter != stage.parameter:
        raise ValueError("input snapshot differs from requested stage")
    count = stage.parameter["control"]["ntraj"]
    if len(list(stage.directory.glob("checkpoint_*.h5"))) != count:
        raise ValueError(f"expected {count} checkpoint files")
    for index in range(count):
        _verify_pair(stage, window, index)


def status(experiment: Experiment, verbose=True) -> dict[Path, bool]:
    complete = {}
    for stage in experiment.stages:
        reason = "complete"
        if stage.parent and not complete[stage.parent]:
            reason = "blocked by incomplete equilibrium start"
        elif not (stage.directory / "completed.json").exists():
            reason = "missing successful exit"
        else:
            try:
                if read(stage.directory / "completed.json") != {"exit_code": 0}:
                    raise ValueError("missing successful exit")
                verify(stage)
            except (KeyError, OSError, ValueError, TypeError, IndexError) as error:
                reason = str(error)
        complete[stage.directory] = reason == "complete"
        if verbose:
            print(stage.directory.relative_to(experiment.workspace), reason)
    return complete
