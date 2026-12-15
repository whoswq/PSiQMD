"""Own the PMF output files, scientific identity and run record for either solver."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import sys
from typing import Any

import numpy as np

from .estimators import Solution
from .profile import SpatialProfile
from .project import AnalysisProject
from .resources import ResourceLimits
from .samples import SampleStore

HARTREE_TO_KCAL_MOL = 4.3597447222060e-18 * 6.02214076e23 / 4184
RESULT_FILES = {
    "summary.json",
    "profile.csv",
    "state_overlap.csv",
    "states.csv",
    "resampling_replicates.npz",
    "run_history.json",
    "target_weights.npy",
    "target_weight_state_id.npy",
    "target_weight_trajectory_id.npy",
    "target_weight_step.npy",
}


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    return value


def _file_record(path: Path) -> dict[str, Any]:
    stat = path.stat()
    return {
        "path": str(path),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def prepare_output(directory: Path, overwrite: bool) -> None:
    if directory.exists() and not directory.is_dir():
        raise ValueError(f"output path exists and is not a directory: {directory}")
    existing = [directory / name for name in RESULT_FILES if (directory / name).exists()]
    if existing and not overwrite:
        raise FileExistsError(
            "analysis output already exists; choose another output.directory or "
            f"pass --overwrite: {[str(path) for path in sorted(existing)]}."
        )
    if overwrite:
        for path in existing:
            if not path.is_file() and not path.is_symlink():
                raise ValueError(f"refusing to replace non-file analysis output: {path}.")
            path.unlink()
    directory.mkdir(parents=True, exist_ok=True)


def _profile_columns(
    profile: SpatialProfile, uncertainty: dict[str, np.ndarray]
) -> list[tuple[str, np.ndarray]]:
    columns = [
        ("coordinate", profile.coordinate),
        ("primitive_density", profile.primitive_density),
        ("ppi_density", profile.ppi_density),
        ("contraction_density", profile.contraction_density),
        ("force_density", profile.force_density),
        ("ppi_flux_derivative", profile.flux_derivative),
        ("ppi_covariance_correction", profile.covariance_correction),
        ("primitive_pmf_hartree", profile.primitive_pmf),
        ("ppi_pmf_hartree", profile.ppi_pmf),
        (
            "ppi_minus_primitive_pmf_hartree",
            profile.ppi_pmf - profile.primitive_pmf,
        ),
        (
            "primitive_pmf_kcal_mol",
            profile.primitive_pmf * HARTREE_TO_KCAL_MOL,
        ),
        (
            "ppi_pmf_kcal_mol",
            profile.ppi_pmf * HARTREE_TO_KCAL_MOL,
        ),
        (
            "local_frame_ess_lower_bound",
            profile.local_frame_ess_lower_bound,
        ),
    ]
    for estimator in ("primitive", "ppi"):
        for name in ("standard_error", "ci_low", "ci_high"):
            key = f"{estimator}_{name}"
            if key in uncertainty:
                columns.append((f"{key}_hartree", uncertainty[key]))
                columns.append(
                    (
                        f"{key}_kcal_mol",
                        uncertainty[key] * HARTREE_TO_KCAL_MOL,
                    )
                )
    return columns


def write_outputs(
    project: AnalysisProject,
    resources: ResourceLimits,
    store: SampleStore,
    bias_diagnostics: Any,
    solution: Solution,
    profile: SpatialProfile,
    uncertainty_arrays: dict[str, np.ndarray],
    uncertainty_metadata: dict[str, Any],
    *,
    estimator: str,
    unbiasing_equation: str,
    observable_projection: str,
    state_free_energy_reference: str,
    script_name: str,
    wall_seconds: float,
) -> dict[str, Any]:
    destination = project.output.directory
    columns = _profile_columns(profile, uncertainty_arrays)
    np.savetxt(
        destination / "profile.csv",
        np.column_stack([values for _, values in columns]),
        delimiter=",",
        header=",".join(name for name, _ in columns),
        comments="",
        fmt="%.17g",
    )
    np.savetxt(
        destination / "state_overlap.csv",
        solution.state_overlap,
        delimiter=",",
        fmt="%.17g",
    )
    np.savetxt(
        destination / "states.csv",
        np.column_stack(
            (
                np.arange(len(store.states)),
                store.centers,
                store.force_constants,
                store.state_counts,
                solution.free_energies,
            )
        ),
        delimiter=",",
        header=("window_id,center,force_constant,sample_count," "reduced_free_energy"),
        comments="",
        fmt="%.17g",
    )
    if project.uncertainty.retain_profiles and uncertainty_arrays:
        np.savez_compressed(
            destination / "resampling_replicates.npz",
            coordinate=profile.coordinate,
            **{name: values for name, values in uncertainty_arrays.items() if values.ndim == 2},
        )
    if project.output.write_target_weights:
        copies = {
            "target_weights.npy": Path(solution.target_weights.filename),
            "target_weight_state_id.npy": Path(store.state_id.filename),
            "target_weight_trajectory_id.npy": Path(store.trajectory_id.filename),
            "target_weight_step.npy": Path(store.step.filename),
        }
        for name, source in copies.items():
            shutil.copyfile(source, destination / name)

    summary: dict[str, Any] = {
        "schema_version": 1,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "estimator": estimator,
        "unbiasing_equation": unbiasing_equation,
        "observable_projection": observable_projection,
        "spatial_reconstruction": (
            "common_fine_histogram_gaussian_convolution_analytic_derivative"
        ),
        "analysis_project": {
            "path": str(project.path),
        },
        "scientific_identity": {
            "umbrella_schema_version": store.schema_version,
            "ppi_observable_convention_id": store.convention_id,
            "bias_placement_id": store.placement_id,
            "bead_count": store.bead_count,
            "beta_hartree_inverse": store.beta,
            "coordinate_value_kind": store.coordinate_value_kind,
            "coordinate_topology": store.coordinate_topology,
            "coordinate_period": store.coordinate_period,
            "reaction_coordinate_type": store.reaction_coordinate_type,
            "reaction_coordinate_definition": (store.reaction_coordinate_definition),
            "model_definition": (store.model_definition),
        },
        "input": {
            "window_count": len(store.states),
            "sample_count": store.sample_count,
            "burn_frames_per_trajectory": project.input.burn_frames,
            "frame_stride": project.input.frame_stride,
            "parameter_files": [str(state.parameter_path) for state in store.states],
            "trajectory_files": [
                _file_record(path) for state in store.states for path in state.trajectory_paths
            ],
        },
        "resources": {
            "threads": resources.threads,
            "memory_mib": resources.memory_mib,
            "cache_directory": (
                None if resources.cache_directory is None else str(resources.cache_directory)
            ),
            "keep_cache": resources.keep_cache,
            "retained_cache_workspace": (str(store.workspace) if resources.keep_cache else None),
            "maximum_input_loader_bytes_estimate": (store.maximum_input_loader_bytes),
            "sample_cache_bytes": store.cache_bytes,
            "analysis_cache_kind": bias_diagnostics.kind,
            "analysis_cache_bytes": bias_diagnostics.bytes,
            "analysis_cache_diagnostics": _jsonable(getattr(bias_diagnostics, "diagnostics", {})),
            "cache_build_chunk_frames": bias_diagnostics.chunk_frames,
            "cache_kernel_numba_parallel": bias_diagnostics.numba_parallel,
            "cache_build_wall_seconds": bias_diagnostics.wall_seconds,
            "solver_chunk_frames": solution.chunk_frames,
        },
        "solver": {
            "tolerance": project.solver.tolerance,
            "max_evaluations": project.solver.max_evaluations,
            "minimum_state_overlap": project.solver.minimum_state_overlap,
            "evaluations": solution.evaluations,
            "wall_seconds": solution.wall_seconds,
            "maximum_residual": solution.maximum_residual,
            "maximum_state_normalization_residual": (solution.maximum_state_normalization_residual),
            "overlap_row_sum_residual": solution.overlap_row_sum_residual,
            "overlap_balance_residual": solution.overlap_balance_residual,
            "target_effective_sample_size": (solution.target_effective_sample_size),
            "maximum_target_weight": solution.maximum_target_weight,
            "state_free_energy_reference": state_free_energy_reference,
            "state_free_energies_reduced": solution.free_energies,
        },
        "profile": {
            "coordinate_range": project.profile.coordinate_range,
            "report_range": project.profile.report_range,
            "qualification_range": project.profile.qualification_range,
            **profile.diagnostics,
        },
        "quality_limits": _jsonable(project.quality.__dict__),
        "uncertainty": uncertainty_metadata,
        "outputs": {
            "profile": "profile.csv",
            "state_overlap": "state_overlap.csv",
            "states": "states.csv",
            "replicates": (
                "resampling_replicates.npz"
                if project.uncertainty.retain_profiles and uncertainty_arrays
                else None
            ),
            "target_weights_written": project.output.write_target_weights,
        },
        "wall_seconds": wall_seconds,
    }
    (destination / "summary.json").write_text(
        json.dumps(_jsonable(summary), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    history = {
        "schema_version": 1,
        "timestamp_utc": summary["generated_utc"],
        "script": script_name,
        "command": list(sys.argv),
        "config": {
            "path": str(project.path),
        },
        "inputs": summary["input"],
        "outputs": summary["outputs"],
        "summary": {
            "estimator": estimator,
            "sample_count": store.sample_count,
            "target_effective_sample_size": (solution.target_effective_sample_size),
            "wall_seconds": wall_seconds,
        },
    }
    (destination / "run_history.json").write_text(
        json.dumps(_jsonable(history), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary
