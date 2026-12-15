#!/usr/bin/env python3
"""Input-driven scalar-CV WHAM with complete PPI reconstruction.

Fixed distinguished-bead sampling uses standard one-dimensional histogram
WHAM.  Cyclic log-sum sampling uses the exact deterministic
posterior-weighted all-bead channel: each source-window path contributes one
unit of fractional histogram mass, and the posterior cancels the path-level
log-sum bias to recover the scalar WHAM equation.  All primitive,
contraction, and force-projection channels use the same posterior and WHAM
weights before the common Gaussian/PPI reconstruction.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import time

import numpy as np
from scipy.optimize import root
from scipy.special import logsumexp

from . import analysis
from .estimators import Solution, check_overlap_connectivity, wrapped_displacement
from .profile import ProfileHistogram


@dataclass(frozen=True)
class WhamSolution:
    """One converged binned-WHAM solution and its diagnostics."""

    free_energies: np.ndarray
    probability_mass: np.ndarray
    overlap: np.ndarray
    maximum_residual: float
    maximum_state_normalization_residual: float
    evaluations: int


def _residual_jacobian(
    variables: np.ndarray,
    counts_by_window: np.ndarray,
    reduced_bias: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    windows = counts_by_window.shape[0]
    free = np.concatenate(([0.0], variables))
    sample_counts = np.sum(counts_by_window, axis=1)
    if np.any(sample_counts <= 0.0):
        raise ValueError("every WHAM window must contain samples.")
    total_counts = np.sum(counts_by_window, axis=0)
    active = total_counts > 0.0
    denominator = logsumexp(
        np.log(sample_counts)[:, None] + free[:, None] - reduced_bias[:, active],
        axis=0,
    )
    window_weights = np.exp(free[:, None] - reduced_bias[:, active] - denominator)
    normalization = window_weights @ total_counts[active]
    residual = np.log(normalization[1:])
    state_probability = sample_counts[:, None] * window_weights
    cross = (window_weights * total_counts[active]) @ state_probability.T
    jacobian = np.eye(windows) - cross / normalization[:, None]
    return residual, jacobian[1:, 1:]


def solve_histogram_wham(
    counts_by_window: np.ndarray,
    reduced_bias: np.ndarray,
    *,
    tolerance: float = 1.0e-10,
    initial_free: np.ndarray | None = None,
    max_evaluations: int = 300,
) -> WhamSolution:
    """Solve standard binned WHAM with an analytic Jacobian in log space."""
    counts = np.asarray(counts_by_window, dtype=np.float64)
    bias = np.asarray(reduced_bias, dtype=np.float64)
    if counts.ndim != 2 or bias.shape != counts.shape:
        raise ValueError("counts and reduced_bias must have the same 2D shape.")
    if not np.all(np.isfinite(bias)):
        raise ValueError("nonfinite reduced bias in histogram WHAM")
    if np.any(counts < 0.0) or not np.all(np.isfinite(counts)):
        raise ValueError("WHAM counts must be finite and nonnegative.")
    initial = (
        np.zeros(counts.shape[0] - 1, dtype=np.float64)
        if initial_free is None
        else (
            np.asarray(initial_free, dtype=np.float64)[1:]
            - float(np.asarray(initial_free, dtype=np.float64)[0])
        )
    )
    # MINPACK starts at a radius proportional to the warm start norm,
    # except at zero. Roundoff in a symmetric central solution can otherwise
    # prevent even the first step of a nonsymmetric resampling solve.
    if np.all(np.abs(initial) < np.sqrt(np.finfo(float).eps)):
        initial = np.zeros_like(initial)
    if initial.size == 0:
        result_variables = initial
        evaluations = 1
        message = "single-state WHAM has no free-energy variables"
    else:
        result = root(
            lambda value: _residual_jacobian(value, counts, bias)[0],
            initial,
            jac=lambda value: _residual_jacobian(value, counts, bias)[1],
            method="hybr",
            options={"xtol": tolerance, "maxfev": max_evaluations},
        )
        result_variables = result.x
        evaluations = int(result.nfev)
        message = str(result.message)
    residual_values = _residual_jacobian(result_variables, counts, bias)[0]
    residual = 0.0 if residual_values.size == 0 else float(np.max(np.abs(residual_values)))
    if not np.all(np.isfinite(result_variables)) or residual > 10.0 * tolerance:
        raise RuntimeError(f"WHAM did not converge; residual={residual:.3e}, " f"message={message}")
    free_gauge = np.concatenate(([0.0], result_variables))
    sample_counts = np.sum(counts, axis=1)
    total_counts = np.sum(counts, axis=0)
    active = total_counts > 0.0
    log_denominator = logsumexp(
        np.log(sample_counts)[:, None] + free_gauge[:, None] - bias[:, active],
        axis=0,
    )
    # Normalize in log space. A large common bias must not overflow
    # exp(-log_denominator) or introduce 0 * inf in unoccupied bins.
    log_mass = np.log(total_counts[active]) - log_denominator
    log_mass -= logsumexp(log_mass)
    probability_mass = np.zeros(total_counts.size, dtype=np.float64)
    probability_mass[active] = np.exp(log_mass)
    log_states = log_mass[None, :] - bias[:, active]
    free = -logsumexp(log_states, axis=1)
    reconstructed_states = np.exp(log_states + free[:, None])
    state_residual = float(np.max(np.abs(np.sum(reconstructed_states, axis=1) - 1.0)))
    responsibility = np.exp(
        np.log(sample_counts)[:, None] + free_gauge[:, None] - bias[:, active] - log_denominator
    )
    overlap = reconstructed_states @ responsibility.T
    if not np.isfinite(overlap).all() or state_residual > 10 * tolerance:
        raise RuntimeError("WHAM state probabilities failed normalization")
    return WhamSolution(
        free_energies=free,
        probability_mass=probability_mass,
        overlap=overlap,
        maximum_residual=residual,
        maximum_state_normalization_residual=state_residual,
        evaluations=evaluations,
    )


@dataclass(frozen=True)
class HistogramCacheDiagnostics:
    bytes: int
    chunk_frames: int
    wall_seconds: float
    kind: str
    numba_parallel: bool = False


def _reduced_bias(store, coordinates, centers, springs):
    delta = wrapped_displacement(
        coordinates, centers, store.coordinate_topology, store.coordinate_period
    )
    return 0.5 * store.beta * springs * delta**2


def _cache_observations(store, grid, resources, workspace: Path):
    """Assign each path one total count. Fixed placement has a single entry of weight one."""
    started = time.perf_counter()
    shape = store.coordinate.shape
    cyclic = bool(store.placement_id)
    size = store.coordinate.size * (12 if cyclic else 4)
    resources.require_cache_space(workspace, size, "WHAM bins and posterior probabilities")
    indices = np.lib.format.open_memmap(
        workspace / "bins.npy", mode="w+", dtype=np.int32, shape=shape
    )
    posterior = np.ones((1, 1))
    if cyclic:
        posterior = np.lib.format.open_memmap(
            workspace / "posterior.npy", mode="w+", dtype=np.float64, shape=shape
        )
    centers, springs = store.centers, store.force_constants
    for rows in grid.blocks():
        indices[rows] = grid.indices(rows)
        if cyclic:
            state = store.state_id[rows]
            reduced = _reduced_bias(
                store, store.coordinate[rows], centers[state, None], springs[state, None]
            )
            weights = np.exp(reduced.min(axis=1, keepdims=True) - reduced)
            posterior[rows] = weights / weights.sum(axis=1, keepdims=True)
    diagnostics = HistogramCacheDiagnostics(
        size,
        grid.chunk,
        time.perf_counter() - started,
        "cyclic_posterior_histogram_sample_bin_and_weight"
        if cyclic
        else "fixed_histogram_sample_bin",
    )
    return indices, np.broadcast_to(posterior, shape), diagnostics


def _solve_paths(store, project, histogram, indices, posterior, bias, spec, initial_free):
    """Apply the same posterior to the WHAM counts, force and contraction channels."""
    started = time.perf_counter()
    states, bins = bias.shape
    counts = np.zeros_like(bias)

    def contributions(rows):
        if spec is None:
            return posterior[rows]
        return posterior[rows] * spec.multiplicity[rows, None]

    for rows in histogram.blocks():
        linear = store.state_id[rows, None].astype(np.int64) * bins + indices[rows]
        counts += np.bincount(
            linear.ravel(), weights=contributions(rows).ravel(), minlength=states * bins
        ).reshape(states, bins)
    if spec is None and not np.allclose(
        counts.sum(axis=1), store.state_counts, rtol=1e-12, atol=1e-10
    ):
        raise RuntimeError("WHAM histograms lost complete path counts")
    result = solve_histogram_wham(
        counts,
        bias,
        tolerance=project.solver.tolerance,
        max_evaluations=project.solver.max_evaluations,
        initial_free=initial_free,
    )
    check_overlap_connectivity(result.overlap, project.solver.minimum_state_overlap)

    pooled = counts.sum(axis=0)
    per_count = np.divide(
        result.probability_mass, pooled, out=np.zeros_like(pooled), where=pooled > 0
    )
    label = "central" if spec is None else "replicate"
    path_weights = np.lib.format.open_memmap(
        store.workspace / f"target_weights_{label}.npy",
        mode="w+",
        dtype=np.float64,
        shape=(store.sample_count,),
    )
    squared = 0.0
    for rows in histogram.blocks():
        local = contributions(rows) * per_count[indices[rows]]
        histogram.add(rows, indices[rows], local)
        path_weights[rows] = local.sum(axis=1)
        squared += np.dot(path_weights[rows], path_weights[rows])
    path_weights.flush()
    if not np.allclose(histogram.mass, result.probability_mass, rtol=0, atol=5e-10):
        raise RuntimeError("WHAM path weights failed to reproduce the histogram")
    balanced = counts.sum(axis=1)[:, None] * result.overlap
    solution = Solution(
        free_energies=result.free_energies,
        target_weights=path_weights,
        state_overlap=result.overlap,
        target_effective_sample_size=float(1 / squared),
        maximum_target_weight=float(path_weights.max()),
        maximum_residual=result.maximum_residual,
        maximum_state_normalization_residual=result.maximum_state_normalization_residual,
        overlap_row_sum_residual=float(np.max(np.abs(result.overlap.sum(axis=1) - 1))),
        overlap_balance_residual=float(np.max(np.abs(balanced - balanced.T))),
        evaluations=result.evaluations,
        chunk_frames=histogram.chunk,
        wall_seconds=time.perf_counter() - started,
    )
    return solution, histogram.finish(project.quality)


def prepare(store, project, resources, workspace):
    grid = ProfileHistogram(store, project.profile, resources)
    states, bins = len(store.states), grid.centers.size
    if 8 * (12 * states * bins + 4 * states**2) > resources.memory_bytes:
        raise MemoryError("WHAM histogram and state matrices exceed resources.memory_mib")
    bias = _reduced_bias(
        store, grid.centers[None, :], store.centers[:, None], store.force_constants[:, None]
    )
    indices, posterior, diagnostics = _cache_observations(store, grid, resources, workspace)
    copies = 1 if project.uncertainty.method == "none" else 2
    resources.require_cache_space(workspace, copies * store.sample_count * 8, "WHAM path weights")

    def solve(spec=None, initial_free=None):
        histogram = ProfileHistogram(store, project.profile, resources)
        return _solve_paths(store, project, histogram, indices, posterior, bias, spec, initial_free)

    return (
        solve,
        diagnostics,
        {
            "estimator": "cyclic_posterior_weighted_all_bead_histogram_wham"
            if store.placement_id
            else "one_dimensional_histogram_wham",
            "unbiasing_equation": "one_dimensional_histogram_wham",
            "observable_projection": "source_window_posterior_weighted_all_bead"
            if store.placement_id
            else "distinguished_bead",
            "state_free_energy_reference": "normalized_unbiased_target",
            "script_name": "scripts.pimd.free_energy.wham",
        },
    )


if __name__ == "__main__":
    analysis.main(__doc__, prepare)
