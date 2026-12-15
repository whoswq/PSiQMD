#!/usr/bin/env python3
"""Adapted from opendf 5cb1cca7. Deterministic reference checks for cyclic single-insertion umbrellas."""

from __future__ import annotations

from itertools import product
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from scripts.pimd.free_energy import estimators as fe  # noqa: E402


def main() -> int:
    coordinate = np.asarray([-0.31, 0.08, 0.24, -0.13])
    center = 0.05
    force_constant = 4.0
    beta = 7.5
    component_energy = 0.5 * force_constant * np.square(coordinate - center)
    component_reduced = beta * component_energy
    marginal_reduced = float(fe.cyclic_marginal_reduced_bias(component_reduced))
    expected_marginal = 0.5418530377655668
    if abs(marginal_reduced - expected_marginal) > 2.0e-15:
        raise RuntimeError(f"cyclic log-mean reference mismatch: {marginal_reduced:.17g}.")
    shifted = np.exp(-(component_reduced - np.min(component_reduced)))
    posterior = shifted / np.sum(shifted)
    expected_posterior = np.asarray(
        [
            0.061517024376045136,
            0.42403413354170610,
            0.25008827502268322,
            0.26436056705956557,
        ]
    )
    np.testing.assert_allclose(posterior, expected_posterior, atol=2.0e-16)

    step = 1.0e-6
    finite_difference = np.empty_like(coordinate)
    for index in range(coordinate.size):
        plus = coordinate.copy()
        minus = coordinate.copy()
        plus[index] += step
        minus[index] -= step
        plus_energy = 0.5 * force_constant * np.square(plus - center)
        minus_energy = 0.5 * force_constant * np.square(minus - center)
        finite_difference[index] = (
            float(fe.cyclic_marginal_reduced_bias(beta * plus_energy))
            - float(fe.cyclic_marginal_reduced_bias(beta * minus_energy))
        ) / (2.0 * step * beta)
    analytic = posterior * force_constant * (coordinate - center)
    np.testing.assert_allclose(finite_difference, analytic, rtol=0.0, atol=3.0e-10)

    beta_step = 1.0e-6
    beta_derivative = (
        float(fe.cyclic_marginal_reduced_bias((beta + beta_step) * component_energy))
        - float(fe.cyclic_marginal_reduced_bias((beta - beta_step) * component_energy))
    ) / (2.0 * beta_step)
    posterior_mean_energy = float(np.dot(posterior, component_energy))
    if abs(beta_derivative - posterior_mean_energy) > 2.0e-10:
        raise RuntimeError("cyclic beta derivative does not equal posterior component energy.")

    grid = np.linspace(-1.0, 1.0, 5)
    bead_count = 4
    spring = 0.7
    fixed_partition = 0.0
    cyclic_partition = 0.0
    for state in product(grid, repeat=bead_count):
        path = np.asarray(state)
        action = 0.3 * float(np.sum(path * path))
        action += spring * float(np.sum(np.square(path - np.roll(path, -1))))
        component = beta * 0.5 * 0.9 * np.square(path - 0.2)
        fixed_partition += np.exp(-action - component[0])
        cyclic_partition += np.exp(-action) * float(np.mean(np.exp(-component)))
    relative_partition_error = abs(cyclic_partition / fixed_partition - 1.0)
    if relative_partition_error > 5.0e-14:
        raise RuntimeError(
            "cyclic and fixed finite-bead partition sums differ: "
            f"relative error {relative_partition_error:.8g}."
        )

    print(
        "PASS: cyclic marginal umbrella reference; "
        f"gradient max error={np.max(np.abs(finite_difference - analytic)):.3e}, "
        f"partition relative error={relative_partition_error:.3e}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
