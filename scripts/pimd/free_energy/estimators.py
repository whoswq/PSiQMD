"""Single-insertion bias and source-response density in Hartree atomic units."""

from dataclasses import dataclass
from typing import Any
import numpy as np


def cyclic_marginal_reduced_bias(component_bias_reduced: Any) -> np.ndarray:
    """Return the cyclic single-insertion marginal reduced bias.

    The final axis enumerates equivalent imaginary-time insertion positions.
    For component reduced biases ``b_s`` this evaluates
    ``-log(mean(exp(-b_s)))`` with a minimum shift, preserving the required
    ``1 / N_bead`` normalization exactly.
    """
    bias = np.asarray(component_bias_reduced, dtype=np.float64)
    if bias.ndim == 0 or bias.shape[-1] == 0:
        raise ValueError("component_bias_reduced must have a nonempty final bead axis.")
    if not np.all(np.isfinite(bias)):
        raise ValueError("component_bias_reduced contains non-finite values.")
    minimum = np.min(bias, axis=-1)
    shifted_sum = np.sum(np.exp(-(bias - minimum[..., np.newaxis])), axis=-1)
    if not np.all(np.isfinite(shifted_sum)) or np.any(shifted_sum <= 0.0):
        raise ValueError("component_bias_reduced does not define a positive finite marginal.")
    return minimum + np.log(float(bias.shape[-1])) - np.log(shifted_sum)


def ppi_density(
    beta: float,
    bead_count: int,
    density: np.ndarray,
    contraction_density: np.ndarray,
    mean_contraction: float,
    projected_force_derivative: np.ndarray,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Combine the same-kernel density, contraction and force-flux channels.

    Atomic units with hbar=1. P=1 requests the classical surface. For P>1 the
    force projection is J M^-1 F_phys and the derivative acts on the grid point.
    """
    if bead_count == 1:
        return 0.0, np.zeros_like(density), np.zeros_like(density), density.copy()
    prefactor = beta**2 / (12.0 * bead_count**2)
    covariance = mean_contraction * density - contraction_density
    flux_derivative = prefactor * projected_force_derivative
    result = density + covariance + flux_derivative
    if not np.all(np.isfinite(result)):
        raise FloatingPointError("nonfinite PPI density")
    return prefactor, covariance, flux_derivative, result


@dataclass
class Solution:
    free_energies: np.ndarray
    target_weights: np.memmap
    state_overlap: np.ndarray
    target_effective_sample_size: float
    maximum_target_weight: float
    maximum_residual: float
    maximum_state_normalization_residual: float
    overlap_row_sum_residual: float
    overlap_balance_residual: float
    evaluations: int
    chunk_frames: int
    wall_seconds: float


def check_overlap_connectivity(overlap: np.ndarray, threshold: float | None) -> None:
    if threshold is None or overlap.shape[0] <= 1:
        return
    bidirectional = np.minimum(overlap, overlap.T)
    visited = np.zeros(overlap.shape[0], dtype=bool)
    visited[0] = True
    pending = [0]
    while pending:
        current = pending.pop()
        neighbors = np.flatnonzero((bidirectional[current] >= threshold) & ~visited)
        for neighbor in neighbors:
            visited[neighbor] = True
            pending.append(int(neighbor))
    if not np.all(visited):
        raise ValueError(
            "umbrella states are disconnected at minimum_state_overlap="
            f"{threshold:.8g}; states unreachable from state 0: "
            f"{np.flatnonzero(~visited).tolist()}."
        )


def wrapped_displacement(
    coordinate: np.ndarray,
    center: float | np.ndarray,
    topology: str,
    period: float | None,
) -> np.ndarray:
    displacement = coordinate - center
    if topology == "linear":
        return displacement
    if topology != "periodic" or period is None:
        raise RuntimeError("invalid periodic reaction-coordinate metadata.")
    return np.remainder(displacement + 0.5 * period, period) - 0.5 * period
