"""Streaming, analytic-Jacobian MBAR / unbinned-WHAM kernels."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import math
from pathlib import Path
import time
from typing import Iterator

import numpy as np
from scipy.optimize import root
from scipy.special import logsumexp

from .estimators import (
    Solution,
    check_overlap_connectivity,
    cyclic_marginal_reduced_bias,
    wrapped_displacement,
)
from .resources import ResourceLimits
from .samples import SampleStore


try:
    from numba import njit, prange
except ImportError:  # pragma: no cover - exercised only in minimal environments
    njit = None
    prange = range


if njit is not None:

    @njit(parallel=True, cache=True)
    def _cyclic_bias_numba(
        coordinate: np.ndarray,
        centers: np.ndarray,
        force_constants: np.ndarray,
        beta: float,
        periodic: bool,
        period: float,
        output: np.ndarray,
    ) -> None:
        samples, beads = coordinate.shape
        states = centers.size
        for sample in prange(samples):
            for state in range(states):
                minimum = math.inf
                for bead in range(beads):
                    displacement = coordinate[sample, bead] - centers[state]
                    if periodic:
                        displacement = (displacement + 0.5 * period) % period - 0.5 * period
                    reduced = 0.5 * beta * force_constants[state] * displacement * displacement
                    if reduced < minimum:
                        minimum = reduced
                exponential_sum = 0.0
                for bead in range(beads):
                    displacement = coordinate[sample, bead] - centers[state]
                    if periodic:
                        displacement = (displacement + 0.5 * period) % period - 0.5 * period
                    reduced = 0.5 * beta * force_constants[state] * displacement * displacement
                    exponential_sum += math.exp(-(reduced - minimum))
                output[state, sample] = minimum + math.log(beads) - math.log(exponential_sum)


def _ranges(size: int, chunk_size: int) -> Iterator[tuple[int, int]]:
    for start in range(0, size, chunk_size):
        yield start, min(size, start + chunk_size)


@dataclass(frozen=True)
class BiasCacheDiagnostics:
    path: Path
    shape: tuple[int, int]
    bytes: int
    chunk_frames: int
    numba_parallel: bool
    wall_seconds: float
    kind: str = "configuration_reduced_bias"


def build_reduced_bias_cache(
    store: SampleStore,
    resources: ResourceLimits,
    workspace: Path,
) -> tuple[np.memmap, BiasCacheDiagnostics]:
    """Build ``u_kn`` once without allocating a state-by-frame matrix in RAM."""
    states = len(store.states)
    samples = store.sample_count
    resources.require_cache_space(
        workspace,
        states * samples * np.dtype(np.float64).itemsize,
        "reduced-bias matrix",
    )
    bias = np.lib.format.open_memmap(
        workspace / "reduced_bias.npy",
        mode="w+",
        dtype=np.float64,
        shape=(states, samples),
    )
    bytes_per_sample = 8 * (6 * store.observable_bead_count + states + 8)
    chunk_frames = resources.chunk_size(
        bytes_per_sample=bytes_per_sample,
        concurrent_tasks=1,
        maximum=1_000_000,
    )
    centers = store.centers
    force_constants = store.force_constants
    use_numba = njit is not None and store.placement_id == 1
    if use_numba:
        resources.configure_numba()
    started = time.perf_counter()
    for start, stop in _ranges(samples, chunk_frames):
        coordinate = np.asarray(store.coordinate[start:stop], dtype=np.float64)
        output = bias[:, start:stop]
        if store.placement_id == 0:
            scalar_coordinate = coordinate[:, 0]
            for state in range(states):
                displacement = wrapped_displacement(
                    scalar_coordinate,
                    centers[state],
                    store.coordinate_topology,
                    store.coordinate_period,
                )
                output[state] = 0.5 * store.beta * force_constants[state] * np.square(displacement)
        elif use_numba:
            _cyclic_bias_numba(
                coordinate,
                centers,
                force_constants,
                store.beta,
                store.coordinate_topology == "periodic",
                0.0 if store.coordinate_period is None else store.coordinate_period,
                output,
            )
        else:
            for state in range(states):
                displacement = wrapped_displacement(
                    coordinate,
                    centers[state],
                    store.coordinate_topology,
                    store.coordinate_period,
                )
                reduced_components = (
                    0.5 * store.beta * force_constants[state] * np.square(displacement)
                )
                output[state] = cyclic_marginal_reduced_bias(reduced_components)
        if not np.all(np.isfinite(output)):
            raise FloatingPointError(
                f"non-finite reduced umbrella bias in frames [{start}, {stop})."
            )
    bias.flush()
    diagnostics = BiasCacheDiagnostics(
        path=Path(bias.filename),
        shape=(states, samples),
        bytes=states * samples * 8,
        chunk_frames=chunk_frames,
        numba_parallel=use_numba,
        wall_seconds=float(time.perf_counter() - started),
    )
    return bias, diagnostics


def state_counts_for_multiplicity(
    store: SampleStore,
    multiplicity: np.ndarray | None,
    resources: ResourceLimits,
) -> np.ndarray:
    if multiplicity is None:
        return store.state_counts
    if multiplicity.shape != (store.sample_count,):
        raise ValueError("sample multiplicity has the wrong shape.")
    if multiplicity.dtype.kind not in "iuf":
        raise ValueError("sample multiplicity must be numeric.")
    counts = np.zeros(len(store.states), dtype=np.float64)
    chunk_size = resources.chunk_size(
        bytes_per_sample=8 * 4,
        concurrent_tasks=1,
        maximum=1_000_000,
    )
    for start, stop in _ranges(store.sample_count, chunk_size):
        local_multiplicity = np.asarray(multiplicity[start:stop], dtype=np.float64)
        if np.any(local_multiplicity < 0.0) or not np.all(np.isfinite(local_multiplicity)):
            raise ValueError("sample multiplicity must be finite and nonnegative.")
        counts += np.bincount(
            np.asarray(store.state_id[start:stop], dtype=np.int64),
            weights=local_multiplicity,
            minlength=len(store.states),
        )
    rounded = np.rint(counts).astype(np.int64)
    if not np.allclose(counts, rounded, rtol=0.0, atol=0.0):
        raise ValueError("sample multiplicity must produce integer state counts.")
    if np.any(rounded <= 0):
        raise ValueError("every resampled umbrella state must retain samples.")
    return rounded


class _StreamingMbarEquations:
    """Cached MBAR residual and analytic Jacobian over memory-mapped chunks."""

    def __init__(
        self,
        bias: np.ndarray,
        counts: np.ndarray,
        multiplicity: np.ndarray | None,
        resources: ResourceLimits,
    ):
        self.bias = bias
        self.counts = np.asarray(counts, dtype=np.int64)
        self.multiplicity = multiplicity
        self.log_counts = np.log(self.counts.astype(np.float64))
        self.resources = resources
        self.chunk_size = resources.chunk_size(
            bytes_per_sample=8 * (3 * self.counts.size + 6),
            concurrent_tasks=resources.threads,
            maximum=500_000,
        )
        self.ranges = tuple(_ranges(bias.shape[1], self.chunk_size))
        self.executor = (
            None if resources.threads == 1 else ThreadPoolExecutor(max_workers=resources.threads)
        )
        self._variables: np.ndarray | None = None
        self._residual: np.ndarray | None = None
        self._jacobian: np.ndarray | None = None
        self._normalization: np.ndarray | None = None
        self._cross: np.ndarray | None = None

    def close(self) -> None:
        if self.executor is not None:
            self.executor.shutdown(wait=True)
            self.executor = None

    def _chunk(self, item: tuple[int, int, np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
        start, stop, free = item
        bias = np.asarray(self.bias[:, start:stop], dtype=np.float64)
        denominator = logsumexp(
            self.log_counts[:, None] + free[:, None] - bias,
            axis=0,
        )
        state_weight = np.exp(free[:, None] - bias - denominator[None, :])
        if self.multiplicity is None:
            weighted_state = state_weight
            normalization = np.sum(state_weight, axis=1)
        else:
            sample_weight = np.asarray(self.multiplicity[start:stop], dtype=np.float64)
            weighted_state = state_weight * sample_weight[None, :]
            normalization = np.sum(weighted_state, axis=1)
        cross = (weighted_state @ state_weight.T) * self.counts[None, :]
        return normalization, cross

    def evaluate(self, variables: np.ndarray) -> None:
        variables = np.asarray(variables, dtype=np.float64)
        if self._variables is not None and np.array_equal(variables, self._variables):
            return
        free = np.concatenate(([0.0], variables))
        tasks = ((start, stop, free) for start, stop in self.ranges)
        if self.executor is None:
            partials = map(self._chunk, tasks)
        else:
            partials = self.executor.map(self._chunk, tasks)
        normalization = np.zeros(self.counts.size, dtype=np.float64)
        cross = np.zeros((self.counts.size, self.counts.size), dtype=np.float64)
        for local_normalization, local_cross in partials:
            normalization += local_normalization
            cross += local_cross
        if np.any(normalization <= 0.0) or not np.all(np.isfinite(normalization)):
            raise FloatingPointError("MBAR state normalization became nonpositive or non-finite.")
        residual = np.log(normalization[1:])
        jacobian = np.eye(self.counts.size) - (cross / normalization[:, None])
        self._variables = variables.copy()
        self._residual = residual
        self._jacobian = jacobian[1:, 1:]
        self._normalization = normalization
        self._cross = cross

    def residual(self, variables: np.ndarray) -> np.ndarray:
        self.evaluate(variables)
        assert self._residual is not None
        return self._residual

    def jacobian(self, variables: np.ndarray) -> np.ndarray:
        self.evaluate(variables)
        assert self._jacobian is not None
        return self._jacobian

    @property
    def normalization(self) -> np.ndarray:
        if self._normalization is None:
            raise RuntimeError("MBAR equations have not been evaluated.")
        return self._normalization

    @property
    def cross(self) -> np.ndarray:
        if self._cross is None:
            raise RuntimeError("MBAR equations have not been evaluated.")
        return self._cross


def _write_target_weights(
    bias: np.ndarray,
    free: np.ndarray,
    counts: np.ndarray,
    multiplicity: np.ndarray | None,
    resources: ResourceLimits,
    workspace: Path,
    label: str,
) -> tuple[np.memmap, float, float]:
    samples = bias.shape[1]
    weight_path = workspace / f"target_weights_{label}.npy"
    weight_bytes = samples * np.dtype(np.float64).itemsize
    existing_bytes = weight_path.stat().st_size if weight_path.exists() else 0
    resources.require_cache_space(
        workspace,
        max(0, weight_bytes - existing_bytes),
        f"target weights ({label})",
    )
    weights = np.lib.format.open_memmap(
        weight_path,
        mode="w+",
        dtype=np.float64,
        shape=(samples,),
    )
    chunk_size = resources.chunk_size(
        bytes_per_sample=8 * (2 * counts.size + 6),
        concurrent_tasks=1,
        maximum=1_000_000,
    )
    log_counts = np.log(counts.astype(np.float64))
    log_normalizer = -math.inf
    for start, stop in _ranges(samples, chunk_size):
        denominator = logsumexp(
            log_counts[:, None] + free[:, None] - np.asarray(bias[:, start:stop]),
            axis=0,
        )
        raw = -denominator
        if multiplicity is not None:
            local_multiplicity = np.asarray(multiplicity[start:stop], dtype=np.float64)
            positive = local_multiplicity > 0.0
            raw = np.full(raw.shape, -np.inf, dtype=np.float64)
            raw[positive] = -denominator[positive] + np.log(local_multiplicity[positive])
        weights[start:stop] = raw
        log_normalizer = float(np.logaddexp(log_normalizer, logsumexp(raw)))
    if not np.isfinite(log_normalizer):
        raise FloatingPointError("unbiased target weights have zero total mass.")
    squared_sum = 0.0
    maximum = 0.0
    for start, stop in _ranges(samples, chunk_size):
        local = np.exp(np.asarray(weights[start:stop]) - log_normalizer)
        weights[start:stop] = local
        squared_sum += float(np.dot(local, local))
        if local.size:
            maximum = max(maximum, float(np.max(local)))
    weights.flush()
    if squared_sum <= 0.0 or not np.isfinite(squared_sum):
        raise FloatingPointError("target-weight squared sum is invalid.")
    return weights, 1.0 / squared_sum, maximum


def solve_mbar(
    store: SampleStore,
    bias: np.ndarray,
    resources: ResourceLimits,
    workspace: Path,
    *,
    tolerance: float,
    max_evaluations: int,
    minimum_state_overlap: float | None,
    multiplicity: np.ndarray | None = None,
    initial_free: np.ndarray | None = None,
    label: str = "central",
) -> Solution:
    """Solve MBAR with bounded RAM and write normalized target weights."""
    if bias.shape != (len(store.states), store.sample_count):
        raise ValueError("reduced-bias cache has the wrong shape.")
    counts = state_counts_for_multiplicity(store, multiplicity, resources)
    return solve_mbar_from_counts(
        counts,
        bias,
        resources,
        workspace,
        tolerance=tolerance,
        max_evaluations=max_evaluations,
        minimum_state_overlap=minimum_state_overlap,
        multiplicity=multiplicity,
        initial_free=initial_free,
        label=label,
    )


def solve_mbar_from_counts(
    counts: np.ndarray,
    bias: np.ndarray,
    resources: ResourceLimits,
    workspace: Path,
    *,
    tolerance: float,
    max_evaluations: int,
    minimum_state_overlap: float | None,
    multiplicity: np.ndarray | None = None,
    initial_free: np.ndarray | None = None,
    label: str = "central",
) -> Solution:
    """Solve configuration-level MBAR independently of an HDF5 sample schema."""
    counts = np.asarray(counts)
    if (
        bias.ndim != 2
        or counts.shape != (bias.shape[0],)
        or counts.size == 0
        or bias.shape[1] == 0
        or not np.all(np.isfinite(counts))
        or np.any(counts <= 0)
        or np.any(counts != np.rint(counts))
    ):
        raise ValueError("MBAR requires positive integer counts and a K-by-N bias matrix.")
    if multiplicity is None:
        total = bias.shape[1]
    else:
        multiplicity = np.asarray(multiplicity)
        if (
            multiplicity.shape != (bias.shape[1],)
            or not np.all(np.isfinite(multiplicity))
            or np.any(multiplicity < 0)
        ):
            raise ValueError("invalid MBAR sample multiplicities.")
        total = np.sum(multiplicity)
    if np.sum(counts) != total:
        raise ValueError("MBAR state counts must sum to sample multiplicity.")
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("MBAR tolerance must be positive and finite.")
    if isinstance(max_evaluations, bool) or max_evaluations < 1:
        raise ValueError("MBAR max_evaluations must be positive.")
    if minimum_state_overlap is not None and (
        not np.isfinite(minimum_state_overlap) or not 0 < minimum_state_overlap <= 1
    ):
        raise ValueError("minimum_state_overlap must lie in (0, 1].")
    for start, stop in _ranges(bias.shape[1], 65536):
        if not np.all(np.isfinite(bias[:, start:stop])):
            raise ValueError("MBAR reduced biases must be finite.")
    initial = (
        np.zeros(counts.size - 1, dtype=np.float64)
        if initial_free is None
        else np.asarray(initial_free, dtype=np.float64)[1:]
        - float(np.asarray(initial_free, dtype=np.float64)[0])
    )
    if initial.shape != (counts.size - 1,) or not np.all(np.isfinite(initial)):
        raise ValueError("initial MBAR free energies have the wrong shape or values.")
    # MINPACK starts at a radius proportional to the warm start norm,
    # except at zero. Roundoff in a symmetric central solution can otherwise
    # prevent even the first step of a nonsymmetric resampling solve.
    if np.all(np.abs(initial) < np.sqrt(np.finfo(float).eps)):
        initial = np.zeros_like(initial)
    equations = _StreamingMbarEquations(bias, counts, multiplicity, resources)
    started = time.perf_counter()
    try:
        if initial.size == 0:
            variables = initial
            evaluations = 1
            message = "single-state MBAR has no free-energy variables"
        else:
            with resources.native_thread_scope(1):
                result = root(
                    equations.residual,
                    initial,
                    jac=equations.jacobian,
                    method="hybr",
                    options={"xtol": tolerance, "maxfev": max_evaluations},
                )
            variables = result.x
            evaluations = int(result.nfev)
            message = str(result.message)
        equations.evaluate(variables)
        residual = (
            0.0 if variables.size == 0 else float(np.max(np.abs(equations.residual(variables))))
        )
        if not np.all(np.isfinite(variables)) or residual > 10.0 * tolerance:
            raise RuntimeError(
                "analytic-Jacobian MBAR did not converge; "
                f"residual={residual:.3e}, message={message}."
            )
        free = np.concatenate(([0.0], variables))
        normalization = equations.normalization.copy()
        overlap = equations.cross.copy()
    finally:
        equations.close()

    state_residual = float(np.max(np.abs(normalization - 1.0)))
    overlap_row_residual = float(np.max(np.abs(np.sum(overlap, axis=1) - 1.0)))
    balance_residual = float(
        np.max(np.abs(counts[:, None] * overlap - counts[None, :] * overlap.T))
    )
    check_overlap_connectivity(overlap, minimum_state_overlap)
    target_weights, target_ess, maximum_weight = _write_target_weights(
        bias,
        free,
        counts,
        multiplicity,
        resources,
        workspace,
        label,
    )
    return Solution(
        free_energies=free,
        target_weights=target_weights,
        state_overlap=overlap,
        target_effective_sample_size=target_ess,
        maximum_target_weight=maximum_weight,
        maximum_residual=residual,
        maximum_state_normalization_residual=state_residual,
        overlap_row_sum_residual=overlap_row_residual,
        overlap_balance_residual=balance_residual,
        evaluations=evaluations,
        chunk_frames=equations.chunk_size,
        wall_seconds=float(time.perf_counter() - started),
    )
