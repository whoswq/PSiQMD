"""Memory-mapped, trajectory-aware umbrella sample storage."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any, Iterable

import h5py
import numpy as np

from .estimators import cyclic_marginal_reduced_bias
from .resources import ResourceLimits
from .project import (
    CYCLIC_PLACEMENT,
    FIXED_PLACEMENT,
    AnalysisProject,
    ProjectWindow,
)


@dataclass(frozen=True)
class TrajectorySegment:
    state_id: int
    trajectory_id: int
    start: int
    stop: int


@dataclass(frozen=True)
class WindowState:
    window_id: int
    center: float
    force_constant: float
    sample_count: int
    trajectory_ids: tuple[int, ...]
    parameter_path: Path
    trajectory_paths: tuple[Path, ...]


@dataclass
class SampleStore:
    """Pooled path frames backed by NumPy ``.npy`` memory maps."""

    workspace: Path
    coordinate: np.memmap
    force_projection: np.memmap
    contraction: np.memmap
    state_id: np.memmap
    trajectory_id: np.memmap
    step: np.memmap
    states: tuple[WindowState, ...]
    trajectory_segments: tuple[TrajectorySegment, ...]
    schema_version: int
    convention_id: int
    placement_id: int
    bead_count: int
    observable_bead_count: int
    beta: float
    coordinate_value_kind: str
    coordinate_topology: str
    coordinate_period: float | None
    reaction_coordinate_type: str
    reaction_coordinate_definition: dict[str, Any]
    model_definition: dict[str, Any]
    maximum_input_loader_bytes: int

    @property
    def sample_count(self) -> int:
        return int(self.contraction.shape[0])

    @property
    def cache_bytes(self) -> int:
        return int(
            sum(
                array.nbytes
                for array in (
                    self.coordinate,
                    self.force_projection,
                    self.contraction,
                    self.state_id,
                    self.trajectory_id,
                    self.step,
                )
            )
        )

    @property
    def state_counts(self) -> np.ndarray:
        return np.asarray([state.sample_count for state in self.states], dtype=np.int64)

    @property
    def centers(self) -> np.ndarray:
        return np.asarray([state.center for state in self.states], dtype=np.float64)

    @property
    def force_constants(self) -> np.ndarray:
        return np.asarray([state.force_constant for state in self.states], dtype=np.float64)

    def flush(self) -> None:
        for array in (
            self.coordinate,
            self.force_projection,
            self.contraction,
            self.state_id,
            self.trajectory_id,
            self.step,
        ):
            array.flush()


def _open_memmap(
    workspace: Path, name: str, dtype: np.dtype[Any], shape: tuple[int, ...]
) -> np.memmap:
    return np.lib.format.open_memmap(
        workspace / f"{name}.npy",
        mode="w+",
        dtype=dtype,
        shape=shape,
    )


def grouped_segments(
    segments: Iterable[TrajectorySegment],
) -> dict[int, tuple[TrajectorySegment, ...]]:
    """Group matching trajectory IDs across umbrella states."""
    result: dict[int, list[TrajectorySegment]] = {}
    for segment in segments:
        result.setdefault(segment.trajectory_id, []).append(segment)
    return {
        identifier: tuple(sorted(items, key=lambda item: item.state_id))
        for identifier, items in sorted(result.items())
    }


_PATH_UNITS = (
    "atomic units: Cartesian bead positions (bohr), propagation momenta, "
    "positive gradients, energies (hartree), pressure (hartree/bohr^3)"
)
_CYCLIC_DIAGNOSTICS = (
    "umbrella_component_mean_energy",
    "umbrella_effective_bead_count",
    "umbrella_weight_entropy",
    "umbrella_max_bead_weight",
)


def _string(value: Any) -> str:
    return value.decode("utf-8") if isinstance(value, bytes) else str(value)


def _counter(file: h5py.File, name: str) -> int:
    value = file.attrs[name]
    if not isinstance(value, np.integer) or value < 0:
        raise ValueError(f"{file.filename}: invalid integer {name}")
    return int(value)


def _same_coordinate(raw: dict, cv: dict) -> bool:
    """Check selections and composition without duplicating the native unit parser."""
    if cv["implementation_version"] != 1 or raw["type"] != cv["type"]:
        return False
    if raw["type"] == "linear_combination":
        return len(raw["terms"]) == len(cv["terms"]) and all(
            _same_coordinate(a["coordinate"], b["coordinate"])
            and (isinstance(a["coefficient"], str) or a["coefficient"] == b["coefficient"])
            for a, b in zip(raw["terms"], cv["terms"])
        )
    key = "coordinate_index" if raw["type"] == "coordinate_component" else "atoms"
    return raw[key] == cv[key]


def _inspect(file: h5py.File, window: ProjectWindow) -> tuple[dict[str, Any], int, int]:
    """Cross-check the v5 header against its own input and expected sampling grid."""
    path = file.filename
    if (
        _counter(file, "format_version") != 5
        or _string(file.attrs["kind"]) != "trajectory"
        or _string(file.attrs["units"]) != _PATH_UNITS
        or _string(file.attrs["physical_constants"]) != "CODATA 2022"
    ):
        raise ValueError(f"{path}: expected native v5 trajectory in Hartree atomic units")
    definition = json.loads(_string(file.attrs["definition"]))
    solver = definition["solver"]
    meta = definition["umbrella"]
    umbrella = solver["umbrella"]
    cyclic = window.placement == CYCLIC_PLACEMENT
    if (
        solver["method"] != "pimd"
        or solver["action"] != "trotter"
        or solver["ppi_estimator_mode"] != "free_energy"
        or solver["nbead"] != window.bead_count
        or meta["schema_version"] != (2 if cyclic else 1)
        or meta["input"] != window.umbrella
        or umbrella["window_id"] != window.window_id
        or umbrella["coordinate_layout"] != window.umbrella["coordinate_layout"]
        or umbrella["placement"] != window.umbrella["placement"]
        or umbrella["bias"]["type"] != "harmonic"
        or not _same_coordinate(
            window.umbrella["reaction_coordinate"], umbrella["reaction_coordinate"]
        )
    ):
        raise ValueError(f"{path}: incompatible window, input, schema or placement")
    cv = umbrella["reaction_coordinate"]
    if (
        meta["value_kind"] not in ("angle", "length", "dimensionless")
        or meta["topology"] not in ("linear", "periodic")
        or (meta["topology"] == "periodic") != (cv["type"] == "dihedral")
        or not np.isclose(
            meta["period"],
            2 * np.pi if meta["topology"] == "periodic" else 0,
            atol=1e-13,
            rtol=1e-13,
        )
    ):
        raise ValueError(f"{path}: incompatible CV definition or topology")
    masses = np.asarray(definition["system"]["physical_mass"])
    if masses.ndim != 1 or masses.size == 0 or not np.isfinite(masses).all() or (masses <= 0).any():
        raise ValueError(f"{path}: physical masses must be finite and positive")
    if not np.isclose(
        definition["beta"] * definition["thermostat"]["temperature"], 1.0, rtol=1e-13, atol=1e-13
    ):
        raise ValueError(f"{path}: inconsistent thermostat and beta")
    center = umbrella["bias"]["center"]
    spring = umbrella["bias"]["force_constant"]
    if (
        not np.isfinite([center, spring, solver["dt"], definition["beta"]]).all()
        or spring < 0
        or solver["dt"] <= 0
        or definition["beta"] <= 0
    ):
        raise ValueError(f"{path}: invalid bias, time step or inverse temperature")
    for field in ("center", "force_constant"):
        raw = window.umbrella["bias"][field]
        if isinstance(raw, (int, float)) and raw != umbrella["bias"][field]:
            raise ValueError(f"{path}: normalized bias differs from numeric input")
    if "barostat" in definition and definition["barostat"]["type"] != "isotropic":
        raise ValueError(f"{path}: only isotropic NPT is supported")
    if ("barostat" in definition) != ("barostat" in window.parameter):
        raise ValueError(f"{path}: incompatible ensemble")
    if definition["model"]["type"] != window.parameter["model"]["type"]:
        raise ValueError(f"{path}: incompatible physical model")
    schedule = definition["control"]
    original = window.parameter["control"]
    initial = schedule["initial_sample"]
    interval = schedule["sample_interval"]
    if (
        initial != original.get("initial_sample", False)
        or interval != original.get("sample_interval", 0)
        or interval <= 0
        or schedule["nstep"] != original["nstep"]
    ):
        raise ValueError(f"{path}: incompatible sample schedule")
    rows = _counter(file, "valid_sample_count")
    expected = schedule["nstep"] // interval
    if rows != expected + initial or _counter(file, "last_sample_step") != expected * interval:
        raise ValueError(f"{path}: incomplete trajectory or invalid sample count")
    return definition, _counter(file, "trajectory_id"), rows


def _identity(definition: dict[str, Any]) -> dict[str, Any]:
    """Scientific inputs shared by all states. An NPT cell belongs to a trajectory."""
    solver = definition["solver"]
    umbrella = solver["umbrella"]
    meta = definition["umbrella"]
    return {
        "beta": definition["beta"],
        "model": definition["model"],
        "system": definition["system"],
        "dt": solver["dt"],
        "sample_interval": definition["control"]["sample_interval"],
        "barostat": definition.get("barostat"),
        "fixed_cell": None if "barostat" in definition else definition.get("cell"),
        "placement": umbrella["placement"],
        "cv": umbrella["reaction_coordinate"],
        "layout": umbrella["coordinate_layout"],
        "descriptor": {
            key: meta[key]
            for key in ("schema_version", "value_kind", "topology", "period", "cv_type_id")
        },
    }


def _check_close(file: h5py.File, name: str, observed: np.ndarray, target: np.ndarray) -> None:
    if not np.allclose(observed, target, atol=1e-12, rtol=1e-11):
        raise ValueError(f"{file.filename}: inconsistent {name}")


def _read_blocks(file: h5py.File, definition: dict[str, Any], rows: int, chunk: int):
    """Verify every published sample, including rows dropped by burn or stride."""
    solver = definition["solver"]
    bias = solver["umbrella"]["bias"]
    meta = definition["umbrella"]
    schedule = definition["control"]
    cyclic = meta["schema_version"] == 2
    suffix = "_beads" if cyclic else ""
    fields = ("reaction_coordinate", "ppi_cv_force_projection")
    if any(key + ("_beads" if not cyclic else "") in file for key in fields):
        raise ValueError(f"{file.filename}: mixed fixed and cyclic datasets")
    shape = (solver["nbead"],) if cyclic else ()
    beta = definition["beta"]
    for start in range(0, rows, chunk):
        stop = min(start + chunk, rows)

        def read(key: str, tail: tuple[int, ...] = ()) -> np.ndarray:
            ds = file[key]
            if ds.shape != (rows, *tail) or ds.dtype != (
                np.uint64 if key == "sample_step" else np.float64
            ):
                raise ValueError(f"{file.filename}: invalid shape or type for {key}")
            data = ds[start:stop]
            if not np.isfinite(data).all():
                raise ValueError(f"{file.filename}: nonfinite {key}")
            return data

        steps = read("sample_step")
        expected = (np.arange(start, stop) + (not schedule["initial_sample"])) * schedule[
            "sample_interval"
        ]
        if not np.array_equal(steps, expected):
            raise ValueError(f"{file.filename}: invalid sample_step grid")
        _check_close(file, "time", read("time"), steps * solver["dt"])
        if "barostat" in definition:
            read("pressure")
            volume = read("volume")
            if np.any(volume <= 0):
                raise ValueError(f"{file.filename}: invalid volume")
            _check_close(
                file, "volume", volume, np.linalg.det(read("cell", (9,)).reshape(-1, 3, 3))
            )
            read("force_cell", (9,))
        potential = read("potential_energy")
        contraction = read("force_contraction")
        if np.any(contraction < 0):
            raise ValueError(f"{file.filename}: negative force contraction")
        coordinate = read(fields[0] + suffix, shape).reshape(stop - start, -1)
        projection = read(fields[1] + suffix, shape).reshape(stop - start, -1)
        delta = coordinate - bias["center"]
        if meta["topology"] == "periodic":
            period = meta["period"]
            delta = (delta + 0.5 * period) % period - 0.5 * period
        component = 0.5 * bias["force_constant"] * delta**2
        if cyclic:
            reduced = beta * component
            energy = cyclic_marginal_reduced_bias(reduced) / beta
            shifted = reduced - np.min(reduced, axis=1, keepdims=True)
            weights = np.exp(-shifted)
            normalization = weights.sum(axis=1)
            weights /= normalization[:, None]
            diagnostics = (
                (weights * component).sum(axis=1),
                1 / (weights**2).sum(axis=1),
                np.log(normalization) + (weights * shifted).sum(axis=1),
                weights.max(axis=1),
            )
            for name, values in zip(_CYCLIC_DIAGNOSTICS, diagnostics):
                _check_close(file, name, read(name), values)
        else:
            energy = component[:, 0]
        _check_close(file, "umbrella_bias_energy", read("umbrella_bias_energy"), energy)
        _check_close(
            file, "biased_potential_energy", read("biased_potential_energy"), potential + energy
        )
        yield start, coordinate, projection, contraction, steps


def validate_trajectory(file: h5py.File, window: ProjectWindow, identifier: int) -> dict[str, Any]:
    """Use the production reader before declaring a workflow stage reusable."""
    definition, observed, rows = _inspect(file, window)
    if observed != identifier:
        raise ValueError(f"{file.filename}: unexpected trajectory ID")
    chunk = max(1, min(8192, 262144 // window.bead_count))
    for _ in _read_blocks(file, definition, rows, chunk):
        pass
    return definition


def build_sample_store(
    project: AnalysisProject, resources: ResourceLimits, workspace: Path
) -> SampleStore:
    """Pool complete path observations into disk arrays in window and trajectory order."""
    windows = project.input.windows
    burn = project.input.burn_frames
    stride = project.input.frame_stride
    beads = windows[0].bead_count
    width = 1 if windows[0].placement == FIXED_PLACEMENT else beads
    states = []
    segments = []
    reference = None
    offset = 0
    for window in windows:
        first = offset
        by_id = {}
        bias = None
        for path in window.trajectory_paths:
            with h5py.File(path, "r") as file:
                definition, identifier, rows = _inspect(file, window)
            identity = _identity(definition)
            if reference is None:
                reference = identity
            if identity != reference:
                raise ValueError(
                    f"{path}: incompatible model, system, temperature, CV, time grid or ensemble"
                )
            normalized = definition["solver"]["umbrella"]["bias"]
            if bias is not None and bias != normalized:
                raise ValueError(f"{path}: inconsistent bias within window")
            bias = normalized
            if identifier in by_id or identifier >= len(window.trajectory_paths):
                raise ValueError(f"{path}: duplicate or out-of-range trajectory ID")
            if rows <= burn:
                raise ValueError(f"{path}: burn removes all valid frames")
            by_id[identifier] = (path, len(range(burn, rows, stride)))
        if project.input.expected_trajectories not in (None, len(by_id)):
            raise ValueError(f"{window.parameter_path}: unexpected trajectory count")
        paths = []
        for identifier in sorted(by_id):
            path, count = by_id[identifier]
            paths.append(path)
            segments.append(TrajectorySegment(window.window_id, identifier, offset, offset + count))
            offset += count
        states.append(
            WindowState(
                window.window_id,
                bias["center"],
                bias["force_constant"],
                offset - first,
                tuple(sorted(by_id)),
                window.parameter_path,
                tuple(paths),
            )
        )
    resources.require_cache_space(workspace, offset * (16 * width + 28), "sample store")
    bytes_per_row = 8 * (12 * width + 32)
    chunk = resources.chunk_size(
        bytes_per_sample=bytes_per_row, concurrent_tasks=1, maximum=min(offset, 65536)
    )
    descriptor = reference["descriptor"]
    store = SampleStore(
        workspace=workspace,
        coordinate=_open_memmap(workspace, "coordinate", np.float64, (offset, width)),
        force_projection=_open_memmap(workspace, "force_projection", np.float64, (offset, width)),
        contraction=_open_memmap(workspace, "contraction", np.float64, (offset,)),
        state_id=_open_memmap(workspace, "state_id", np.int32, (offset,)),
        trajectory_id=_open_memmap(workspace, "trajectory_id", np.int64, (offset,)),
        step=_open_memmap(workspace, "step", np.int64, (offset,)),
        states=tuple(states),
        trajectory_segments=tuple(segments),
        schema_version=descriptor["schema_version"],
        convention_id=descriptor["schema_version"],
        placement_id=descriptor["schema_version"] - 1,
        bead_count=beads,
        observable_bead_count=width,
        beta=reference["beta"],
        coordinate_value_kind=descriptor["value_kind"],
        coordinate_topology=descriptor["topology"],
        coordinate_period=descriptor["period"] or None,
        reaction_coordinate_type=reference["cv"]["type"],
        reaction_coordinate_definition=reference["cv"],
        model_definition=reference["model"],
        maximum_input_loader_bytes=chunk * bytes_per_row,
    )
    for segment in segments:
        state = states[segment.state_id]
        path = state.trajectory_paths[segment.trajectory_id]
        with h5py.File(path, "r") as file:
            definition, identifier, rows = _inspect(file, windows[segment.state_id])
            bias = definition["solver"]["umbrella"]["bias"]
            if (
                _identity(definition) != reference
                or segment.trajectory_id != identifier
                or (bias["center"], bias["force_constant"]) != (state.center, state.force_constant)
            ):
                raise ValueError(f"{path}: metadata changed during analysis")
            pos = segment.start
            for start, x, q, c, steps in _read_blocks(file, definition, rows, chunk):
                first = burn - start if start < burn else (burn - start) % stride
                keep = slice(first, None, stride)
                dest = slice(pos, pos + len(steps[keep]))
                store.coordinate[dest] = x[keep]
                store.force_projection[dest] = q[keep]
                store.contraction[dest] = c[keep]
                store.state_id[dest] = segment.state_id
                store.trajectory_id[dest] = identifier
                store.step[dest] = steps[keep]
                pos = dest.stop
            if pos != segment.stop:
                raise RuntimeError(f"{path}: retained sample count changed during analysis")
    store.flush()
    return store
