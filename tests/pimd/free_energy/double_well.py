#!/usr/bin/env python3
"""Adapted from opendf 5cb1cca7. Deterministic 1D double-well validation for PPI free energies.

The physical model is

    U(q) = a (q**2 - q0**2)**2,  hbar = 1.

An independent sinc-DVR Hamiltonian supplies the quantum partition function.
For every bead count L, a symmetric primitive transfer matrix supplies Z_L and
the one-bead mean of F(q)**2/m.  Translation invariance of the ring polymer then
gives

    <C>_L = beta**3 / (24 L**2) * <F(q)**2/m>_L,
    Z_PPI = Z_L exp(-<C>_L).

"""

from __future__ import annotations

import argparse
import csv
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.linalg import eigh


@dataclass(frozen=True)
class Model:
    a: float = 1.0
    q0: float = 1.0
    mass: float = 1.0
    beta: float = 4.0
    domain: float = 4.0
    grid_size: int = 401


def grid(model: Model) -> np.ndarray:
    return np.linspace(-model.domain, model.domain, model.grid_size)


def potential(q: np.ndarray, model: Model) -> np.ndarray:
    return model.a * (q * q - model.q0 * model.q0) ** 2


def force(q: np.ndarray, model: Model) -> np.ndarray:
    return -4.0 * model.a * q * (q * q - model.q0 * model.q0)


def logsumexp(values: np.ndarray) -> float:
    shift = float(np.max(values))
    return shift + float(np.log(np.sum(np.exp(values - shift))))


def sinc_dvr_energies(model: Model) -> np.ndarray:
    """Return eigenenergies of the sinc-DVR Hamiltonian."""
    q = grid(model)
    spacing = float(q[1] - q[0])
    indices = np.arange(model.grid_size)
    separation = indices[:, None] - indices[None, :]
    kinetic = np.empty((model.grid_size, model.grid_size), dtype=np.float64)
    diagonal = separation == 0
    kinetic[diagonal] = np.pi**2 / (6.0 * model.mass * spacing**2)
    nonzero = ~diagonal
    kinetic[nonzero] = (-1.0) ** separation[nonzero] / (
        model.mass * spacing**2 * separation[nonzero] ** 2
    )
    hamiltonian = kinetic
    hamiltonian[diagonal] += potential(q, model)
    return eigh(hamiltonian, eigvals_only=True, check_finite=False, driver="evd")


def exact_log_partition(model: Model) -> float:
    energies = sinc_dvr_energies(model)
    return logsumexp(-model.beta * energies)


def primitive_transfer_result(model: Model, beads: int) -> tuple[float, float]:
    """Return (ln Z_L, <C>_L) from the primitive transfer matrix."""
    if beads <= 0:
        raise ValueError("beads must be positive")
    q = grid(model)
    spacing = float(q[1] - q[0])
    tau = model.beta / float(beads)
    values = potential(q, model)
    half_weight = np.exp(-0.5 * tau * values)
    free_kernel = np.sqrt(model.mass / (2.0 * np.pi * tau)) * np.exp(
        -model.mass * (q[:, None] - q[None, :]) ** 2 / (2.0 * tau)
    )
    transfer = spacing * half_weight[:, None] * free_kernel * half_weight[None, :]
    eigenvalues, eigenvectors = eigh(transfer, check_finite=False, overwrite_a=True, driver="evd")
    eigenvalues = eigenvalues[::-1]
    eigenvectors = eigenvectors[:, ::-1]
    # The continuous kernel is positive definite.  Dense diagonalization can
    # produce tiny negative roundoff eigenvalues near its numerical nullspace.
    threshold = np.finfo(np.float64).eps * eigenvalues[0] * model.grid_size
    eigenvalues[eigenvalues < threshold] = 0.0
    ratios = eigenvalues / eigenvalues[0]
    spectral_weights = ratios**beads
    normalization = float(np.sum(spectral_weights))
    ln_z = beads * float(np.log(eigenvalues[0])) + float(np.log(normalization))

    force_square_over_mass = force(q, model) ** 2 / model.mass
    observable_diagonal = np.einsum(
        "qi,q,qi->i",
        eigenvectors,
        force_square_over_mass,
        eigenvectors,
        optimize=True,
    )
    observable_mean = float(np.dot(spectral_weights, observable_diagonal) / normalization)
    c_mean = model.beta**3 * observable_mean / (24.0 * beads**2)
    return ln_z, c_mean


def fitted_order(beads: np.ndarray, errors: np.ndarray, tail_start: int) -> float:
    selected = (beads >= tail_start) & np.isfinite(errors) & (np.abs(errors) > 0.0)
    if np.count_nonzero(selected) < 3:
        raise ValueError("at least three nonzero tail errors are required")
    slope, _ = np.polyfit(np.log(beads[selected]), np.log(np.abs(errors[selected])), 1)
    return float(-slope)


def convergence_checks(model: Model, reference_log_z: float) -> dict[str, float]:
    """Check the exact spectral reference against finer grid and larger box."""
    finer = Model(**{**model.__dict__, "grid_size": model.grid_size + 100})
    same_spacing_size = (
        int(round(2.0 * (model.domain + 0.5) / (2.0 * model.domain / (model.grid_size - 1)))) + 1
    )
    larger = Model(
        **{**model.__dict__, "domain": model.domain + 0.5, "grid_size": same_spacing_size}
    )
    fine_log_z = exact_log_partition(finer)
    large_log_z = exact_log_partition(larger)
    return {
        "fine_grid_delta_F": abs(fine_log_z - reference_log_z) / model.beta,
        "larger_domain_delta_F": abs(large_log_z - reference_log_z) / model.beta,
    }


def write_csv(path: Path, rows: list[dict[str, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, help="optionally write the convergence table")
    parser.add_argument("--grid-size", type=int, default=401)
    parser.add_argument("--domain", type=float, default=4.0)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.grid_size < 101 or args.grid_size % 2 == 0:
        raise ValueError("--grid-size must be an odd integer >= 101")
    if args.domain <= 2.0:
        raise ValueError("--domain must exceed 2.0 for the default double well")
    model = Model(grid_size=args.grid_size, domain=args.domain)
    bead_sequence = np.asarray([4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128], dtype=int)

    started = time.perf_counter()
    exact_ln_z = exact_log_partition(model)
    exact_free_energy = -exact_ln_z / model.beta
    checks = convergence_checks(model, exact_ln_z)
    rows: list[dict[str, float]] = []
    print("1D symmetric double well: U(q)=a(q^2-q0^2)^2, hbar=1")
    print(
        f"a={model.a:g} q0={model.q0:g} m={model.mass:g} beta={model.beta:g} "
        f"grid={model.grid_size} domain=[-{model.domain:g},{model.domain:g}]"
    )
    print(f"exact spectral ln(Z)={exact_ln_z:.12f} F={exact_free_energy:.12f}")
    print("\n   L          <C>_L       F_primitive-error             F_PPI-error")
    primitive_errors = []
    ppi_errors = []
    for beads in bead_sequence:
        primitive_ln_z, c_mean = primitive_transfer_result(model, int(beads))
        primitive_free_energy = -primitive_ln_z / model.beta
        ppi_free_energy = primitive_free_energy + c_mean / model.beta
        primitive_error = primitive_free_energy - exact_free_energy
        ppi_error = ppi_free_energy - exact_free_energy
        primitive_errors.append(primitive_error)
        ppi_errors.append(ppi_error)
        rows.append(
            {
                "L": int(beads),
                "c_mean": c_mean,
                "primitive_free_energy": primitive_free_energy,
                "ppi_free_energy": ppi_free_energy,
                "primitive_error": primitive_error,
                "ppi_error": ppi_error,
            }
        )
        print(f"{beads:4d}  {c_mean:14.7e}  {primitive_error:24.15e}  {ppi_error:24.15e}")

    primitive_order = fitted_order(bead_sequence, np.asarray(primitive_errors), tail_start=32)
    ppi_order = fitted_order(bead_sequence, np.asarray(ppi_errors), tail_start=32)
    print(
        f"\nlog-log tail fit (L>=32): primitive order={primitive_order:.4f}, "
        f"PPI order={ppi_order:.4f}"
    )
    print(
        "spectral-reference checks: "
        f"fine-grid |delta F|={checks['fine_grid_delta_F']:.3e}, "
        f"larger-domain |delta F|={checks['larger_domain_delta_F']:.3e}"
    )

    # Scientific regression gates use explicit exceptions rather than Python's
    # ``assert`` statement, which can be disabled with ``python -O``.
    if not 1.8 <= primitive_order <= 2.2:
        raise RuntimeError(
            f"primitive convergence order {primitive_order:.8g} is outside [1.8, 2.2]"
        )
    if not 3.7 <= ppi_order <= 4.7:
        raise RuntimeError(f"PPI convergence order {ppi_order:.8g} is outside [3.7, 4.7]")
    if checks["fine_grid_delta_F"] >= 1.0e-8:
        raise RuntimeError(
            "exact spectral reference failed fine-grid convergence: "
            f"|delta F|={checks['fine_grid_delta_F']:.8g} >= 1e-8"
        )
    if checks["larger_domain_delta_F"] >= 1.0e-8:
        raise RuntimeError(
            "exact spectral reference failed domain convergence: "
            f"|delta F|={checks['larger_domain_delta_F']:.8g} >= 1e-8"
        )
    final_primitive_error = abs(float(primitive_errors[-1]))
    final_ppi_error = abs(float(ppi_errors[-1]))
    improvement = final_primitive_error / final_ppi_error
    if improvement < 1.0e3:
        raise RuntimeError(
            "L=128 PPI error improvement is below 1e3: "
            f"primitive={final_primitive_error:.8g}, PPI={final_ppi_error:.8g}, "
            f"ratio={improvement:.8g}"
        )
    print(f"scientific gates: PASS (L=128 error-improvement={improvement:.3e})")

    if args.csv is not None:
        write_csv(args.csv, rows)
        print(f"\nwrote CSV: {args.csv}")
    print(f"elapsed: {time.perf_counter() - started:.3f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
