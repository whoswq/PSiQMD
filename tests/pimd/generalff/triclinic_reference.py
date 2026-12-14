"""Independent six-site Ewald and LJ sums in a full cell, in nm and kJ/mol."""

import itertools
import math
from pathlib import Path
import sys
import tempfile

import numpy as np

from codata2022 import BOHR_NM, HARTREE_KJ_MOL
from compare import DATA, case_input, evaluate


CELL = np.array([[2.0, .35, -.24], [.2, 2.1, .5], [-.17, .26, 2.3]])
XYZ = np.array([[.111, .253, .414], [1.728, .313, .398], [.306, .701, .338],
                [.745, .544, .390], [1.114, .726, .529], [1.245, 1.083, .720]])
CUTOFF = .8
ALPHA = 4.5
KMAX = 8
COULOMB = BOHR_NM * HARTREE_KJ_MOL
SHIFTS = np.array(list(itertools.product(range(-2, 3), repeat=3)))
INDICES = np.array(list(itertools.product(range(-KMAX, KMAX + 1), repeat=3)))
INDICES = INDICES[np.any(INDICES, axis=1)]


def pairs(xyz, cell):
    """The cell heights exceed 1.6 nm and all unshifted separations are below 2 nm."""
    i, j = np.triu_indices(len(xyz), 1)
    raw = xyz[i] - xyz[j]
    images = raw[:, None, :] - SHIFTS @ cell.T
    distance = np.linalg.norm(images, axis=2).min(axis=1)
    keep = distance < CUTOFF
    return i[keep], j[keep], distance[keep]


def ewald(xyz, cell):
    charge = np.tile([.5, -.5], 3)
    i, j, r = pairs(xyz, cell)
    real = np.sum(charge[i] * charge[j] * [math.erfc(ALPHA * d) for d in r] / r)
    # Solve h^T k = 2 pi n for the full set of signed modes. No conjugate
    # pairing, zero mode, background or surface term enters this reference.
    k = 2 * np.pi * (INDICES @ np.linalg.inv(cell))
    k2 = np.sum(k*k, axis=1)
    phase = np.einsum("ki,ji->kj", k, xyz)
    rho = np.sum(np.exp(1j * phase) * charge, axis=1)
    reciprocal = 2 * np.pi / np.linalg.det(cell) * np.sum(np.exp(-k2 / (4 * ALPHA**2)) * abs(rho)**2 / k2)
    self_energy = -ALPHA / np.sqrt(np.pi) * np.sum(charge**2)
    return COULOMB * (real + reciprocal + self_energy)


def lj_tail(xyz, cell):
    sigma = np.tile([.337, .285], 3)
    epsilon = np.tile([.9, .45], 3)
    sigma6 = ((sigma[:, None] + sigma) / 2)**6
    well = 4 * np.sqrt(np.outer(epsilon, epsilon))
    i, j, r = pairs(xyz, cell)
    u = sigma6[i, j] / r**6
    real = np.sum(well[i, j] * u * (u - 1))
    tail = 2 * np.pi / np.linalg.det(cell) * np.sum(
        well * (sigma6**2 / (9 * CUTOFF**9) - sigma6 / (3 * CUTOFF**3)))
    return real + tail


def check_case(probe, name, energy, directory):
    model = case_input(name)["model"]
    gro = directory / (name + ".gro")
    coordinates = (DATA / (name + ".gro")).read_text().splitlines()[:-1]
    components = CELL.ravel()[[0, 4, 8, 3, 6, 1, 7, 2, 5]]
    gro.write_text("\n".join(coordinates) + "\n" + " ".join(map(str, components)) + "\n")
    model.update(input_gro=str(gro), ewald_kmax=KMAX, ewald_alpha=ALPHA / 10,
                 dispersion_correction=(name == "lj6"))
    (result,) = evaluate(probe, [model])
    np.testing.assert_allclose(result["position_nm"], XYZ.ravel(), rtol=0, atol=1e-14)
    np.testing.assert_allclose(result["energy"], energy(XYZ, CELL), rtol=0, atol=1e-6)

    # Differentiate the independent energy so neither Cartesian signs nor
    # off-diagonal stress conventions are inherited from production code.
    step = 1e-6
    force = []
    for delta in step * np.eye(XYZ.size).reshape(-1, *XYZ.shape):
        force.append((energy(XYZ - delta, CELL) - energy(XYZ + delta, CELL)) / (2 * step))
    affine = []
    for delta in step * np.eye(CELL.size).reshape(-1, *CELL.shape):
        plus = np.eye(3) + delta
        minus = np.eye(3) - delta
        derivative = energy(XYZ @ plus.T, plus @ CELL) - energy(XYZ @ minus.T, minus @ CELL)
        affine.append(derivative / (2 * step))
    np.testing.assert_allclose(result["force"], force, rtol=0, atol=2e-5)
    np.testing.assert_allclose(result["virial"], affine, rtol=0, atol=1e-5)
    return model


def check_threaded_mesh(probe, ions):
    # This screening coefficient weights the higher modes enough to expose
    # roundoff from combining reciprocal virials in worker completion order.
    serial = dict(ions, electrostatics_backend="pme", helpme_threads=1, ewald_alpha=1.37,
                  helpme_grid_a=24, helpme_grid_b=28, helpme_grid_c=32)
    parallel = dict(serial, helpme_threads=4)
    reference, first, *repeats = evaluate(probe, [serial] + [parallel] * 16)
    for key in ("energy", "force", "virial"):
        np.testing.assert_allclose(first[key], reference[key], rtol=0, atol=1e-9)
        for result in repeats:
            np.testing.assert_array_equal(result[key], first[key])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        ions = check_case(sys.argv[1], "ions6", ewald, Path(work))
        check_case(sys.argv[1], "lj6", lj_tail, Path(work))
        if sys.argv[2] == "1":
            check_threaded_mesh(sys.argv[1], ions)
