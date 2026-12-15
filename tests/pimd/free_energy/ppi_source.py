#!/usr/bin/env python3
"""Adapted from opendf 5cb1cca7. Deterministic generating-source check for the fixed-bead PPI density.

A two-bead one-dimensional double well is integrated by direct quadrature.
For a Gaussian position source at every reported coordinate, a centered finite
difference of the source-dependent, linearly contracted partition function is
compared with the production density estimator.  This independently fixes the sign and
the beta**2/(12*P**2) coefficient of the physical-force flux divergence.
"""

from __future__ import annotations

from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from scripts.pimd.free_energy import estimators as fe  # noqa: E402


def potential(q: np.ndarray) -> np.ndarray:
    return (q * q - 1.0) ** 2


def force(q: np.ndarray) -> np.ndarray:
    return -4.0 * q * (q * q - 1.0)


def main() -> int:
    beta = 4.0
    beads = 2
    mass = 1.0
    bandwidth = 0.18
    source_step = 2.0e-6
    quadrature = np.linspace(-2.6, 2.6, 161)
    spacing = float(quadrature[1] - quadrature[0])
    tau = beta / beads
    half_weight = np.exp(-0.5 * tau * potential(quadrature))
    free_kernel = np.sqrt(mass / (2.0 * np.pi * tau)) * np.exp(
        -mass * np.square(quadrature[:, np.newaxis] - quadrature[np.newaxis, :]) / (2.0 * tau)
    )
    transfer = spacing * half_weight[:, np.newaxis] * free_kernel * half_weight[np.newaxis, :]
    path_weight = transfer * transfer.T
    q0, q1 = np.meshgrid(quadrature, quadrature, indexing="ij")
    primitive_weight = path_weight.reshape(-1)
    retained = primitive_weight > np.finfo(np.float64).tiny
    primitive_weight = primitive_weight[retained]
    primitive_weight /= np.sum(primitive_weight)
    q0 = q0.reshape(-1)[retained]
    q1 = q1.reshape(-1)[retained]
    f0 = force(q0)
    f1 = force(q1)
    contraction_prefactor = beta**3 / (24.0 * beads**3)
    contraction = contraction_prefactor * (f0 * f0 + f1 * f1) / mass
    mean_contraction = float(np.dot(primitive_weight, contraction))
    coordinate_grid = np.linspace(-1.8, 1.8, 73)

    # Integrate the three fields independently of binning, then apply the
    # production density estimator at the exact quadrature nodes.
    delta = coordinate_grid[:, None] - q0[None, :]
    weighted = (
        primitive_weight
        * np.exp(-0.5 * (delta / bandwidth) ** 2)
        / (np.sqrt(2 * np.pi) * bandwidth)
    )
    flux_gradient = (-delta / bandwidth**2 * weighted) @ (f0 / mass)
    prefactor, _, _, density = fe.ppi_density(
        beta, beads, weighted.sum(axis=1), weighted @ contraction, mean_contraction, flux_gradient
    )
    source_density = np.empty_like(coordinate_grid)
    normalization = 1.0 / (np.sqrt(2.0 * np.pi) * bandwidth)
    inverse_variance = 1.0 / (bandwidth * bandwidth)
    for index, coordinate in enumerate(coordinate_grid):
        displacement = coordinate - q0
        kernel = normalization * np.exp(-0.5 * displacement * displacement * inverse_variance)
        kernel_gradient_q = displacement * inverse_variance * kernel

        def contracted_partition(source_strength: float) -> float:
            source_force = f0 - beads * source_strength * kernel_gradient_q
            source_contraction = (
                contraction_prefactor * (source_force * source_force + f1 * f1) / mass
            )
            return float(
                np.dot(
                    primitive_weight,
                    np.exp(-beta * source_strength * kernel) * (1.0 - source_contraction),
                )
            )

        derivative = (contracted_partition(source_step) - contracted_partition(-source_step)) / (
            2.0 * source_step
        )
        primitive_density = float(np.dot(primitive_weight, kernel))
        source_density[index] = -derivative / beta + mean_contraction * primitive_density

    absolute_error = float(np.max(np.abs(density - source_density)))
    relative_scale = float(np.max(np.abs(source_density)))
    relative_error = absolute_error / relative_scale
    prefactor_error = abs(float(prefactor) - beta**2 / (12.0 * beads**2))
    if relative_error >= 2.0e-8:
        raise RuntimeError(
            "fixed-bead PPI density disagrees with the finite-difference "
            f"generating source: relative max error {relative_error:.8g}."
        )
    if prefactor_error >= 1.0e-15:
        raise RuntimeError(
            f"fixed-bead flux prefactor mismatch: absolute error {prefactor_error:.8g}."
        )
    print(
        "PASS: fixed-bead PPI generating-source density; "
        f"relative max error={relative_error:.3e}, prefactor error={prefactor_error:.3e}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
