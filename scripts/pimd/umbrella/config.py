"""Compile a single placement and temperature into native per-stage inputs."""

from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any


def _unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON field {key}")
        result[key] = value
    return result


def read(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_unique)
    if not isinstance(data, dict):
        raise ValueError(f"{path} must contain a JSON object")
    return data


def positive(value, key):
    if type(value) is not int or value < 1:
        raise ValueError(f"{key} must be a positive integer")
    return value


@dataclass(frozen=True)
class Stage:
    directory: Path
    parameter: dict[str, Any]
    parent: Path | None

    @property
    def source(self) -> Path:
        return self.directory.with_suffix(".json")


@dataclass(frozen=True)
class Experiment:
    workspace: Path
    stages: list[Stage]
    command: list[str]
    concurrency: int
    analysis: dict
    methods: list[str]


def _command(execution, template, binary):
    unknown = set(execution) - {"binary", "launcher", "mode", "mpi_ranks", "max_parallel_windows"}
    if unknown:
        raise ValueError(f"unknown execution keys {sorted(unknown)}")
    executable = str(binary or execution.get("binary", "psipimd"))
    mode = execution.get("mode", "no_para")
    ranks = positive(execution.get("mpi_ranks", 1), "mpi_ranks")
    width = template.get("parallel", {}).get("ranks_per_trajectory")
    if mode not in {"no_para", "traj_para", "calc_para", "hybrid_para"}:
        raise ValueError(f"unknown parallel mode {mode}")
    if mode == "no_para" and ranks != 1:
        raise ValueError("no_para requires one rank")
    if mode == "hybrid_para":
        positive(width, "parallel.ranks_per_trajectory")
    else:
        if width is not None:
            raise ValueError("ranks_per_trajectory requires hybrid_para")
        width = ranks if mode == "calc_para" else 1
    if ranks % width or ranks // width > template["control"]["ntraj"]:
        raise ValueError("invalid MPI groups for trajectory count")
    launcher = execution.get("launcher", "mpiexec")
    prefix = [] if mode == "no_para" else [launcher, "-n", str(ranks)]
    return [*prefix, executable, f"-para_flag={mode}"]


def load(path: Path, workspace: Path | None = None, binary: Path | None = None) -> Experiment:
    path = path.resolve()
    config = read(path)
    unknown = set(config) - {
        "workspace",
        "template",
        "centers",
        "equilibration_steps",
        "execution",
        "analysis",
    }
    if unknown:
        raise ValueError(f"unknown experiment keys {sorted(unknown)}")
    root = (workspace or path.parent / config["workspace"]).resolve()
    template_path = path.parent / config["template"]
    template = read(template_path)
    solver = template["solver"]
    if (
        solver["method"] != "pimd"
        or solver.get("action", "trotter") != "trotter"
        or solver.get("ppi_estimator_mode") != "free_energy"
    ):
        raise ValueError("expected a Trotter pimd template with free_energy measurements")
    if "window_id" in solver["umbrella"] or "center" in solver["umbrella"]["bias"]:
        raise ValueError("the experiment supplies window_id and bias.center")
    if ("initialization" in template) == ("restart" in template):
        raise ValueError("the template needs exactly one first-window initial state")
    if "restart" in template and template["restart"].get("restore_rng", False):
        raise ValueError("neighbor sampling requires a fresh stream for each stage")
    ctrl = template["control"]
    positive(ctrl["ntraj"], "control.ntraj")
    steps = positive(ctrl["nstep"], "control.nstep")
    interval = positive(ctrl["sample_interval"], "control.sample_interval")
    if steps < interval:
        raise ValueError("production must have at least one post-initial sample")
    equilibration = positive(config["equilibration_steps"], "equilibration_steps")
    centers = config["centers"]
    if not isinstance(centers, list) or not centers:
        raise ValueError("centers must be a nonempty ordered array")
    seed = template["random"]["seed"]
    if type(seed) is not int or not 0 <= seed < 2**64:
        raise ValueError("random.seed must be an unsigned 64-bit integer")

    execution = config.get("execution", {})
    command = _command(execution, template, binary)
    concurrency = positive(execution.get("max_parallel_windows", 1), "max_parallel_windows")
    stages = []
    parent = None
    for identifier, center in enumerate(centers):
        window = root / f"window_{identifier:04d}"
        for index, label in enumerate(("equilibration", "production")):
            parameter = deepcopy(template)
            umbrella = parameter["solver"]["umbrella"]
            umbrella["window_id"] = identifier
            umbrella["bias"]["center"] = center
            # psipimd mixes both seed words with the global trajectory ID.
            parameter["random"]["seed"] = (seed + 2 * identifier + index) % 2**64
            if parent is not None:
                parameter.pop("initialization", None)
                parameter["restart"] = {"file": str(parent), "restore_rng": False}
            if not index:
                parameter["control"]["nstep"] = equilibration
            stage = Stage(window / label, parameter, parent)
            stages.append(stage)
            if not index:
                parent = stage.directory

    analysis = config["analysis"].copy()
    methods = analysis.pop("methods", ["mbar"])
    if (
        not isinstance(methods, list)
        or not methods
        or len(set(methods)) != len(methods)
        or set(methods) - {"mbar", "wham"}
    ):
        raise ValueError("analysis.methods requires mbar and/or wham")
    if set(analysis) - {"input", "uncertainty", "profile", "resources", "quality", "solver"}:
        raise ValueError("unknown analysis field")
    inputs = analysis.setdefault("input", {})
    if set(inputs) - {"burn_frames", "frame_stride"}:
        raise ValueError("workflow analysis.input accepts only burn_frames and frame_stride")
    inputs["parameter_files"] = [str(s.directory / "input.json") for s in stages[1::2]]
    inputs["expected_trajectories"] = ctrl["ntraj"]
    analysis["schema_version"] = 1
    uncertainty = analysis.setdefault("uncertainty", {})
    if uncertainty.setdefault("method", "trajectory_jackknife") == "trajectory_jackknife":
        if ctrl["ntraj"] < 2:
            raise ValueError("trajectory_jackknife requires at least two trajectories per window")
        uncertainty.setdefault("retain_profiles", True)
    return Experiment(root, stages, command, concurrency, analysis, methods)
