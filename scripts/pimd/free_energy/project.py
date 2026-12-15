"""Input-driven discovery and strict configuration for umbrella analyses."""

from __future__ import annotations

from dataclasses import dataclass
import glob
import json
from pathlib import Path
from typing import Any


FIXED_PLACEMENT = "single_bead_post_quantization"
CYCLIC_PLACEMENT = "cyclic_single_insertion_marginal"


def _mapping(value: Any, name: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise ValueError(f"{name} must be a JSON object.")
    return dict(value)


def _strict_fields(mapping: dict[str, Any], allowed: set[str], name: str) -> None:
    unknown = set(mapping).difference(allowed)
    if unknown:
        raise ValueError(f"{name} contains unknown fields {sorted(unknown)}.")


def _positive_integer(value: Any, name: str, *, minimum: int = 1) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}.")
    return int(value)


def _finite_float(value: Any, name: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be finite.")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be finite.") from exc
    if not (-float("inf") < result < float("inf")):
        raise ValueError(f"{name} must be finite.")
    return result


def _range(value: Any, name: str) -> tuple[float, float]:
    if not isinstance(value, list) or len(value) != 2:
        raise ValueError(f"{name} must be a two-element JSON array.")
    lower = _finite_float(value[0], f"{name}[0]")
    upper = _finite_float(value[1], f"{name}[1]")
    if not lower < upper:
        raise ValueError(f"{name} must be strictly increasing.")
    return lower, upper


@dataclass(frozen=True)
class ProjectWindow:
    """One sampling-state input and the trajectory files produced from it."""

    parameter_path: Path
    trajectory_paths: tuple[Path, ...]
    window_id: int
    umbrella: dict[str, Any]
    parameter: dict[str, Any]
    placement: str
    bead_count: int
    bead_index: int | None


@dataclass(frozen=True)
class InputConfig:
    windows: tuple[ProjectWindow, ...]
    burn_frames: int
    frame_stride: int
    expected_trajectories: int | None


@dataclass(frozen=True)
class ProfileConfig:
    bins: int
    coordinate_range: tuple[float, float]
    report_range: tuple[float, float]
    qualification_range: tuple[float, float]
    bandwidth: float
    kernel_truncate_sigma: float
    symmetry_type: str
    symmetry_center: float
    zero_reference: str


@dataclass(frozen=True)
class SolverConfig:
    tolerance: float
    max_evaluations: int
    minimum_state_overlap: float | None


@dataclass(frozen=True)
class QualityConfig:
    minimum_target_ess: float
    minimum_local_ess: float
    maximum_primitive_normalization_error: float
    maximum_ppi_normalization_error: float
    maximum_contraction_identity_residual: float
    maximum_boundary_flux: float
    maximum_integral_identity_residual: float
    require_positive_ppi: bool


@dataclass(frozen=True)
class UncertaintyConfig:
    method: str
    replicates: int
    block_length_frames: int | None
    seed: int
    confidence_level: float
    retain_profiles: bool


@dataclass(frozen=True)
class OutputConfig:
    directory: Path
    write_target_weights: bool


@dataclass(frozen=True)
class AnalysisProject:
    """Fully resolved generic umbrella post-processing project."""

    path: Path
    input: InputConfig
    profile: ProfileConfig
    solver: SolverConfig
    quality: QualityConfig
    uncertainty: UncertaintyConfig
    resources_mapping: dict[str, Any]
    output: OutputConfig


def read_project_window(path: Path) -> ProjectWindow:
    parameter = _mapping(json.loads(path.read_text(encoding="utf-8")), str(path))
    solver = _mapping(parameter.get("solver"), "solver")
    if (
        solver.get("method") != "pimd"
        or solver.get("action", "trotter") != "trotter"
        or solver.get("ppi_estimator_mode") != "free_energy"
    ):
        raise ValueError(f"{path}: expected Trotter PIMD and free_energy measurements.")
    beads = _positive_integer(solver.get("nbead"), "nbead")
    umbrella = _mapping(solver.get("umbrella"), "solver.umbrella")
    identifier = _positive_integer(umbrella.get("window_id"), "window_id", minimum=0)
    if umbrella["bias"]["type"] != "harmonic":
        raise ValueError(f"{path}: expected a harmonic bias.")
    placement = umbrella["placement"]["type"]
    bead_index = umbrella["placement"].get("bead_index")
    if placement == FIXED_PLACEMENT:
        if _positive_integer(bead_index, "bead_index", minimum=0) >= beads:
            raise ValueError(f"{path}: distinguished bead outside path.")
    elif placement != CYCLIC_PLACEMENT or "bead_index" in umbrella["placement"]:
        raise ValueError(f"{path}: invalid insertion placement.")
    trajectories = tuple(sorted(path.parent.glob("trajectory_*.h5")))
    if len(trajectories) != _positive_integer(parameter["control"]["ntraj"], "ntraj"):
        raise ValueError(f"{path}: trajectory file count disagrees with ntraj.")
    return ProjectWindow(
        path, trajectories, identifier, umbrella, parameter, placement, beads, bead_index
    )


def _discover_parameter_paths(raw_input: dict[str, Any], base_directory: Path) -> tuple[Path, ...]:
    parameter_glob = raw_input.get("parameter_glob")
    parameter_files = raw_input.get("parameter_files")
    if (parameter_glob is None) == (parameter_files is None):
        raise ValueError("input must define exactly one of parameter_glob or parameter_files.")
    paths: list[Path] = []
    if parameter_glob is not None:
        if not isinstance(parameter_glob, str) or not parameter_glob:
            raise ValueError("input.parameter_glob must be a nonempty string.")
        pattern = Path(parameter_glob)
        resolved_pattern = pattern if pattern.is_absolute() else base_directory / pattern
        paths = [Path(item).resolve() for item in glob.glob(str(resolved_pattern))]
    else:
        if not isinstance(parameter_files, list) or not parameter_files:
            raise ValueError("input.parameter_files must be a nonempty array of path strings.")
        for item in parameter_files:
            if not isinstance(item, str) or not item:
                raise ValueError("input.parameter_files entries must be nonempty strings.")
            path = Path(item)
            paths.append((path if path.is_absolute() else base_directory / path).resolve())
    if len(paths) != len(set(paths)):
        raise ValueError("duplicate parameter files")
    paths.sort()
    if not paths:
        raise ValueError("umbrella project input did not match any parameter files.")
    missing = [str(path) for path in paths if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"parameter files do not exist: {missing}.")
    return tuple(paths)


def _load_inputs(raw: Any, base_directory: Path) -> InputConfig:
    mapping = _mapping(raw, "input")
    _strict_fields(
        mapping,
        {
            "parameter_glob",
            "parameter_files",
            "burn_frames",
            "frame_stride",
            "expected_windows",
            "expected_trajectories",
        },
        "input",
    )
    parameter_paths = _discover_parameter_paths(mapping, base_directory)
    windows = [read_project_window(path) for path in parameter_paths]
    windows.sort(key=lambda item: item.window_id)
    identifiers = [item.window_id for item in windows]
    if identifiers != list(range(len(windows))):
        raise ValueError(
            "project window IDs must be unique and consecutive from zero; " f"found {identifiers}."
        )
    expected_windows = mapping.get("expected_windows")
    if expected_windows is not None:
        expected = _positive_integer(expected_windows, "input.expected_windows")
        if expected != len(windows):
            raise ValueError(f"input.expected_windows={expected}, found {len(windows)}.")
    placements = {item.placement for item in windows}
    bead_counts = {item.bead_count for item in windows}
    coordinate_definitions = {
        json.dumps(item.umbrella["reaction_coordinate"], sort_keys=True) for item in windows
    }
    bead_indices = {item.bead_index for item in windows}
    if len(placements) != 1 or len(bead_counts) != 1:
        raise ValueError("all project inputs must use one placement and one bead count.")
    if len(coordinate_definitions) != 1 or len(bead_indices) != 1:
        raise ValueError(
            "all project inputs must define the same reaction coordinate and " "distinguished bead."
        )
    expected_trajectories_raw = mapping.get("expected_trajectories")
    expected_trajectories = (
        None
        if expected_trajectories_raw is None
        else _positive_integer(expected_trajectories_raw, "input.expected_trajectories")
    )
    return InputConfig(
        windows=tuple(windows),
        burn_frames=_positive_integer(
            mapping.get("burn_frames", 0),
            "input.burn_frames",
            minimum=0,
        ),
        frame_stride=_positive_integer(mapping.get("frame_stride", 1), "input.frame_stride"),
        expected_trajectories=expected_trajectories,
    )


def _load_profile(raw: Any) -> ProfileConfig:
    mapping = _mapping(raw, "profile")
    _strict_fields(
        mapping,
        {
            "bins",
            "coordinate_range",
            "report_range",
            "qualification_range",
            "bandwidth",
            "kernel_truncate_sigma",
            "symmetry",
            "zero_reference",
        },
        "profile",
    )
    coordinate_range = _range(mapping.get("coordinate_range"), "profile.coordinate_range")
    report_range = _range(
        mapping.get("report_range", list(coordinate_range)),
        "profile.report_range",
    )
    qualification_range = _range(
        mapping.get("qualification_range", list(report_range)),
        "profile.qualification_range",
    )
    if not (
        coordinate_range[0]
        <= qualification_range[0]
        <= report_range[0]
        < report_range[1]
        <= qualification_range[1]
        <= coordinate_range[1]
    ):
        raise ValueError("profile ranges must satisfy coordinate >= qualification >= report.")
    symmetry = mapping.get("symmetry", {"type": "none"})
    symmetry_mapping = _mapping(symmetry, "profile.symmetry")
    _strict_fields(symmetry_mapping, {"type", "center"}, "profile.symmetry")
    symmetry_type = symmetry_mapping.get("type", "none")
    if symmetry_type not in ("none", "even"):
        raise ValueError("profile.symmetry.type must be none or even.")
    symmetry_center = _finite_float(symmetry_mapping.get("center", 0.0), "profile.symmetry.center")
    zero_reference = mapping.get("zero_reference", "minimum")
    if zero_reference not in ("minimum", "none"):
        raise ValueError("profile.zero_reference must be minimum or none.")
    bandwidth = _finite_float(mapping.get("bandwidth"), "profile.bandwidth")
    if bandwidth <= 0.0:
        raise ValueError("profile.bandwidth must be positive.")
    bins = _positive_integer(mapping.get("bins"), "profile.bins", minimum=3)
    bin_width = (coordinate_range[1] - coordinate_range[0]) / bins
    if bandwidth < 2.0 * bin_width:
        raise ValueError(
            "profile.bandwidth must span at least two histogram bins; "
            f"got bandwidth={bandwidth:.8g}, bin width={bin_width:.8g}."
        )
    truncate = _finite_float(
        mapping.get("kernel_truncate_sigma", 6.0),
        "profile.kernel_truncate_sigma",
    )
    if truncate < 3.0:
        raise ValueError("profile.kernel_truncate_sigma must be at least 3.")
    return ProfileConfig(
        bins=bins,
        coordinate_range=coordinate_range,
        report_range=report_range,
        qualification_range=qualification_range,
        bandwidth=bandwidth,
        kernel_truncate_sigma=truncate,
        symmetry_type=str(symmetry_type),
        symmetry_center=symmetry_center,
        zero_reference=str(zero_reference),
    )


def _load_solver(raw: Any) -> SolverConfig:
    mapping = _mapping(raw or {}, "solver")
    _strict_fields(
        mapping,
        {"tolerance", "max_evaluations", "minimum_state_overlap"},
        "solver",
    )
    tolerance = _finite_float(mapping.get("tolerance", 1.0e-11), "solver.tolerance")
    if tolerance <= 0.0:
        raise ValueError("solver.tolerance must be positive.")
    overlap_raw = mapping.get("minimum_state_overlap", 1.0e-6)
    if overlap_raw is None:
        overlap = None
    else:
        overlap = _finite_float(overlap_raw, "solver.minimum_state_overlap")
        if overlap <= 0.0 or overlap > 1.0:
            raise ValueError("solver.minimum_state_overlap must lie in (0, 1] or be null.")
    return SolverConfig(
        tolerance=tolerance,
        max_evaluations=_positive_integer(
            mapping.get("max_evaluations", 300),
            "solver.max_evaluations",
        ),
        minimum_state_overlap=overlap,
    )


def _load_quality(raw: Any) -> QualityConfig:
    mapping = _mapping(raw or {}, "quality")
    allowed = {
        "minimum_target_ess",
        "minimum_local_ess",
        "maximum_primitive_normalization_error",
        "maximum_ppi_normalization_error",
        "maximum_contraction_identity_residual",
        "maximum_boundary_flux",
        "maximum_integral_identity_residual",
        "require_positive_ppi",
    }
    _strict_fields(mapping, allowed, "quality")

    def positive(name: str, default: float) -> float:
        value = _finite_float(mapping.get(name, default), f"quality.{name}")
        if value <= 0.0:
            raise ValueError(f"quality.{name} must be positive.")
        return value

    require_positive = mapping.get("require_positive_ppi", True)
    if not isinstance(require_positive, bool):
        raise ValueError("quality.require_positive_ppi must be boolean.")
    return QualityConfig(
        minimum_target_ess=positive("minimum_target_ess", 10.0),
        minimum_local_ess=positive("minimum_local_ess", 5.0),
        maximum_primitive_normalization_error=positive(
            "maximum_primitive_normalization_error", 2.0e-2
        ),
        maximum_ppi_normalization_error=positive("maximum_ppi_normalization_error", 2.0e-2),
        maximum_contraction_identity_residual=positive(
            "maximum_contraction_identity_residual", 1.0e-3
        ),
        maximum_boundary_flux=positive("maximum_boundary_flux", 2.0e-2),
        maximum_integral_identity_residual=positive("maximum_integral_identity_residual", 1.0e-5),
        require_positive_ppi=require_positive,
    )


def _load_uncertainty(raw: Any) -> UncertaintyConfig:
    mapping = _mapping(raw or {}, "uncertainty")
    _strict_fields(
        mapping,
        {
            "method",
            "replicates",
            "block_length_frames",
            "seed",
            "confidence_level",
            "retain_profiles",
        },
        "uncertainty",
    )
    method = mapping.get("method", "none")
    if method not in (
        "none",
        "trajectory_jackknife",
        "moving_block_bootstrap",
    ):
        raise ValueError(
            "uncertainty.method must be none, trajectory_jackknife, " "or moving_block_bootstrap."
        )
    block_raw = mapping.get("block_length_frames")
    block_length = (
        None
        if block_raw is None
        else _positive_integer(block_raw, "uncertainty.block_length_frames")
    )
    replicates = _positive_integer(
        mapping.get("replicates", 0),
        "uncertainty.replicates",
        minimum=0,
    )
    if method == "none" and (replicates != 0 or block_length is not None):
        raise ValueError("uncertainty none requires replicates=0 and no block length.")
    if method == "trajectory_jackknife" and replicates != 0:
        raise ValueError("trajectory jackknife determines its replicate count from trajectory IDs.")
    if method == "moving_block_bootstrap":
        if replicates < 2 or block_length is None:
            raise ValueError(
                "moving-block bootstrap requires replicates>=2 and block_length_frames."
            )
    confidence = _finite_float(
        mapping.get("confidence_level", 0.95),
        "uncertainty.confidence_level",
    )
    if confidence <= 0.0 or confidence >= 1.0:
        raise ValueError("uncertainty.confidence_level must lie in (0, 1).")
    retain = mapping.get("retain_profiles", False)
    if not isinstance(retain, bool):
        raise ValueError("uncertainty.retain_profiles must be boolean.")
    seed = mapping.get("seed", 1729)
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise ValueError("uncertainty.seed must be a nonnegative integer.")
    return UncertaintyConfig(
        method=str(method),
        replicates=replicates,
        block_length_frames=block_length,
        seed=int(seed),
        confidence_level=confidence,
        retain_profiles=retain,
    )


def _load_output(raw: Any, base_directory: Path) -> OutputConfig:
    mapping = _mapping(raw, "output")
    _strict_fields(mapping, {"directory", "write_target_weights"}, "output")
    directory_raw = mapping.get("directory")
    if not isinstance(directory_raw, str) or not directory_raw:
        raise ValueError("output.directory must be a nonempty path string.")
    directory = Path(directory_raw)
    directory = (directory if directory.is_absolute() else base_directory / directory).resolve()
    write_weights = mapping.get("write_target_weights", False)
    if not isinstance(write_weights, bool):
        raise ValueError("output.write_target_weights must be boolean.")
    return OutputConfig(directory=directory, write_target_weights=write_weights)


def load_analysis_project(path: str | Path) -> AnalysisProject:
    """Load one strict analysis JSON and resolve all paths relative to it."""
    source = Path(path).resolve()
    with source.open(encoding="utf-8") as handle:
        raw = json.load(handle)
    mapping = _mapping(raw, "analysis project")
    _strict_fields(
        mapping,
        {
            "schema_version",
            "input",
            "profile",
            "solver",
            "quality",
            "uncertainty",
            "resources",
            "output",
        },
        "analysis project",
    )
    if mapping.get("schema_version") != 1:
        raise ValueError("analysis project schema_version must equal 1.")
    base = source.parent
    resources = _mapping(mapping.get("resources", {}), "resources")
    return AnalysisProject(
        path=source,
        input=_load_inputs(mapping.get("input"), base),
        profile=_load_profile(mapping.get("profile")),
        solver=_load_solver(mapping.get("solver", {})),
        quality=_load_quality(mapping.get("quality", {})),
        uncertainty=_load_uncertainty(mapping.get("uncertainty", {})),
        resources_mapping=resources,
        output=_load_output(mapping.get("output"), base),
    )
