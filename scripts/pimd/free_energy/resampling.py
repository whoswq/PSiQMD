"""Trajectory-aware multiplicities and uncertainty summaries."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterator

import numpy as np
from scipy.stats import t as student_t

from .estimators import Solution
from .profile import SpatialProfile
from .project import AnalysisProject, UncertaintyConfig
from .resources import ResourceLimits
from .samples import (
    SampleStore,
    TrajectorySegment,
    grouped_segments,
)


@dataclass(frozen=True)
class ReplicateSpec:
    index: int
    label: str
    multiplicity: np.memmap


def _multiplicity_map(store: SampleStore, workspace: Path) -> np.memmap:
    path = workspace / "sample_multiplicity.npy"
    return np.lib.format.open_memmap(
        path,
        mode="w+",
        dtype=np.uint32,
        shape=(store.sample_count,),
    )


def _validate_balanced_trajectory_groups(
    store: SampleStore,
) -> dict[int, tuple[TrajectorySegment, ...]]:
    groups = grouped_segments(store.trajectory_segments)
    expected_states = set(range(len(store.states)))
    for identifier, segments in groups.items():
        observed_states = {segment.state_id for segment in segments}
        if observed_states != expected_states or len(segments) != len(store.states):
            raise ValueError(
                "trajectory-aware resampling requires every trajectory ID exactly "
                f"once in every state; ID {identifier} covers states "
                f"{sorted(observed_states)}."
            )
    identifiers_by_state = [set(state.trajectory_ids) for state in store.states]
    if any(item != identifiers_by_state[0] for item in identifiers_by_state[1:]):
        raise ValueError(
            "all umbrella states must expose the same trajectory IDs for " "balanced resampling."
        )
    return groups


def trajectory_jackknife_specs(store: SampleStore, workspace: Path) -> Iterator[ReplicateSpec]:
    groups = _validate_balanced_trajectory_groups(store)
    multiplicity = _multiplicity_map(store, workspace)
    for index, (identifier, segments) in enumerate(groups.items()):
        multiplicity[:] = 1
        for segment in segments:
            multiplicity[segment.start : segment.stop] = 0
        multiplicity.flush()
        yield ReplicateSpec(
            index=index,
            label=f"jackknife_trajectory_{identifier}",
            multiplicity=multiplicity,
        )


def _add_circular_block(
    multiplicity: np.memmap,
    segment: TrajectorySegment,
    local_start: int,
    length: int,
) -> None:
    segment_length = segment.stop - segment.start
    cursor = local_start
    remaining = length
    while remaining > 0:
        piece = min(remaining, segment_length - cursor)
        first = segment.start + cursor
        multiplicity[first : first + piece] += 1
        remaining -= piece
        cursor = 0


def moving_block_bootstrap_specs(
    store: SampleStore,
    workspace: Path,
    config: UncertaintyConfig,
) -> Iterator[ReplicateSpec]:
    if config.block_length_frames is None:
        raise ValueError("moving-block bootstrap requires a block length.")
    _validate_balanced_trajectory_groups(store)
    block_length = config.block_length_frames
    for segment in store.trajectory_segments:
        length = segment.stop - segment.start
        if length < 2 * block_length:
            raise ValueError(
                "each retained trajectory must contain at least two requested "
                f"blocks; state={segment.state_id}, trajectory="
                f"{segment.trajectory_id}, length={length}, block={block_length}."
            )
    rng = np.random.default_rng(config.seed)
    multiplicity = _multiplicity_map(store, workspace)
    for replicate in range(config.replicates):
        multiplicity[:] = 0
        for segment in store.trajectory_segments:
            length = segment.stop - segment.start
            generated = 0
            while generated < length:
                take = min(block_length, length - generated)
                local_start = int(rng.integers(0, length))
                _add_circular_block(multiplicity, segment, local_start, take)
                generated += take
        if int(np.sum(multiplicity, dtype=np.uint64)) != store.sample_count:
            raise RuntimeError("moving-block bootstrap multiplicity accounting failed.")
        multiplicity.flush()
        yield ReplicateSpec(
            index=replicate,
            label=f"bootstrap_{replicate:06d}",
            multiplicity=multiplicity,
        )


def confidence_summary(
    central: np.ndarray,
    replicates: np.ndarray,
    config: UncertaintyConfig,
) -> dict[str, np.ndarray]:
    """Return pointwise standard errors and confidence intervals."""
    values = np.asarray(replicates, dtype=np.float64)
    if values.ndim != central.ndim + 1 or values.shape[1:] != central.shape:
        raise ValueError("replicate profiles do not match the central profile.")
    if values.shape[0] < 2 or not np.all(np.isfinite(values)):
        raise ValueError("at least two finite replicate profiles are required.")
    if config.method == "trajectory_jackknife":
        groups = values.shape[0]
        mean = np.mean(values, axis=0)
        standard_error = np.sqrt((groups - 1.0) / groups * np.sum(np.square(values - mean), axis=0))
        multiplier = float(student_t.ppf(0.5 * (1.0 + config.confidence_level), groups - 1))
        low = central - multiplier * standard_error
        high = central + multiplier * standard_error
    elif config.method == "moving_block_bootstrap":
        standard_error = np.std(values, axis=0, ddof=1)
        tail = 0.5 * (1.0 - config.confidence_level)
        low = np.quantile(values, tail, axis=0)
        high = np.quantile(values, 1.0 - tail, axis=0)
    else:
        raise ValueError("confidence_summary requires a resampling uncertainty method.")
    return {
        "standard_error": standard_error,
        "ci_low": low,
        "ci_high": high,
    }


def _normalized_density_pmf(density: np.ndarray, beta: float) -> np.ndarray:
    result = np.full(density.shape, np.nan, dtype=np.float64)
    positive = density > 0.0
    result[positive] = -np.log(density[positive]) / beta
    return result


def _central_zero_shift(
    normalized_gauge_pmf: np.ndarray,
    pmf: np.ndarray,
) -> float:
    finite = np.isfinite(normalized_gauge_pmf) & np.isfinite(pmf)
    if not np.any(finite):
        raise ValueError("central PMF has no finite zero-reference comparison.")
    differences = normalized_gauge_pmf[finite] - pmf[finite]
    reference = float(np.median(differences))
    if not np.allclose(differences, reference, rtol=0.0, atol=1.0e-10):
        raise RuntimeError("central PMF zero reference is not a constant shift.")
    return reference


def _replicate_specs(
    store: SampleStore,
    project: AnalysisProject,
    workspace: Path,
) -> Iterator[ReplicateSpec]:
    method = project.uncertainty.method
    if method == "trajectory_jackknife":
        yield from trajectory_jackknife_specs(store, workspace)
    elif method == "moving_block_bootstrap":
        yield from moving_block_bootstrap_specs(store, workspace, project.uncertainty)
    elif method != "none":
        raise RuntimeError(f"unsupported uncertainty method {method!r}.")


def _finite_confidence_summary(
    central: np.ndarray,
    replicates: np.ndarray,
    project: AnalysisProject,
) -> dict[str, np.ndarray]:
    valid = np.isfinite(central) & np.all(np.isfinite(replicates), axis=0)
    result = {
        "standard_error": np.full(central.shape, np.nan, dtype=np.float64),
        "ci_low": np.full(central.shape, np.nan, dtype=np.float64),
        "ci_high": np.full(central.shape, np.nan, dtype=np.float64),
    }
    if not np.any(valid):
        raise ValueError("no profile points are finite across all replicates.")
    local = confidence_summary(central[valid], replicates[:, valid], project.uncertainty)
    for name in result:
        result[name][valid] = local[name]
    return result


def run_resampling(
    store: SampleStore,
    central_solution: Solution,
    central_profile: SpatialProfile,
    project: AnalysisProject,
    resources: ResourceLimits,
    workspace: Path,
    solve: Callable[[ReplicateSpec, np.ndarray], tuple[Solution, SpatialProfile]],
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    if project.uncertainty.method == "none":
        return {}, {
            "method": "none",
            "replicates": 0,
        }
    if project.uncertainty.method == "trajectory_jackknife":
        replicate_count = len(grouped_segments(store.trajectory_segments))
    else:
        replicate_count = project.uncertainty.replicates
    if replicate_count < 2:
        raise ValueError(
            "uncertainty estimation requires at least two complete replicates; "
            f"found {replicate_count}."
        )
    resources.require_cache_space(
        workspace,
        store.sample_count * np.dtype(np.uint32).itemsize,
        "resampling multiplicities",
    )
    profile_bytes = replicate_count * central_profile.coordinate.size * 8 * 4
    if profile_bytes > int(0.40 * resources.memory_bytes):
        raise MemoryError(
            "resampling profile arrays require "
            f"{profile_bytes / (1024**2):.1f} MiB, above 40% of the configured "
            "working-memory budget; reduce profile.bins/replicates or increase "
            "resources.memory_mib."
        )
    primitive_common = np.empty(
        (replicate_count, central_profile.coordinate.size), dtype=np.float64
    )
    ppi_common = np.empty_like(primitive_common)
    primitive_own = np.empty_like(primitive_common)
    ppi_own = np.empty_like(primitive_common)
    target_ess = np.empty(replicate_count, dtype=np.float64)
    maximum_weight = np.empty(replicate_count, dtype=np.float64)
    residual = np.empty(replicate_count, dtype=np.float64)

    central_primitive_raw = _normalized_density_pmf(central_profile.primitive_density, store.beta)
    central_ppi_raw = _normalized_density_pmf(central_profile.ppi_density, store.beta)
    primitive_shift = _central_zero_shift(central_primitive_raw, central_profile.primitive_pmf)
    ppi_shift = _central_zero_shift(central_ppi_raw, central_profile.ppi_pmf)

    completed = 0
    for spec in _replicate_specs(store, project, workspace):
        solution, profile = solve(spec, central_solution.free_energies)
        primitive_raw = _normalized_density_pmf(profile.primitive_density, store.beta)
        ppi_raw = _normalized_density_pmf(profile.ppi_density, store.beta)
        primitive_common[spec.index] = primitive_raw - primitive_shift
        ppi_common[spec.index] = ppi_raw - ppi_shift
        primitive_own[spec.index] = profile.primitive_pmf
        ppi_own[spec.index] = profile.ppi_pmf
        target_ess[spec.index] = solution.target_effective_sample_size
        maximum_weight[spec.index] = solution.maximum_target_weight
        residual[spec.index] = solution.maximum_residual
        completed += 1
        print(
            f"resampling {completed}/{replicate_count}: {spec.label}, "
            f"ESS={solution.target_effective_sample_size:.6g}",
            flush=True,
        )
    if completed != replicate_count:
        raise RuntimeError(
            f"resampling produced {completed} replicates, expected {replicate_count}."
        )
    primitive_summary = _finite_confidence_summary(
        central_profile.primitive_pmf, primitive_common, project
    )
    ppi_summary = _finite_confidence_summary(central_profile.ppi_pmf, ppi_common, project)
    arrays = {
        "primitive_common_zero_pmf": primitive_common,
        "ppi_common_zero_pmf": ppi_common,
        "primitive_own_zero_pmf": primitive_own,
        "ppi_own_zero_pmf": ppi_own,
        "target_effective_sample_size": target_ess,
        "maximum_target_weight": maximum_weight,
        "maximum_solver_residual": residual,
        **{f"primitive_{name}": values for name, values in primitive_summary.items()},
        **{f"ppi_{name}": values for name, values in ppi_summary.items()},
    }
    metadata = {
        "method": project.uncertainty.method,
        "replicates": replicate_count,
        "block_length_frames": project.uncertainty.block_length_frames,
        "seed": project.uncertainty.seed,
        "confidence_level": project.uncertainty.confidence_level,
        "minimum_replicate_target_ess": float(np.min(target_ess)),
        "maximum_replicate_target_weight": float(np.max(maximum_weight)),
        "maximum_replicate_solver_residual": float(np.max(residual)),
        "common_zero_reference": ("normalized_density_gauge_shifted_by_central_profile_constant"),
        "own_zero_reference": project.profile.zero_reference,
    }
    return arrays, metadata
