"""Independent OpenMM Reference calculations for five neutral 2 nm cubic systems."""

import math
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

from codata2022 import ATOMIC_TIME_FS, BOHR_NM, ELECTRON_MASS_U, HARTREE_KJ_MOL


DATA = Path(__file__).resolve().parent / "data"
BOX = np.full(3, 2.0)
CUTOFF = 0.8
TOL = 1e-8
ALPHA = math.sqrt(-math.log(2 * TOL)) / CUTOFF
COULOMB = 138.93545764438198  # OpenMM 8.1.1 Reference, kJ nm/(mol e^2)
ENERGY = unit.kilojoule_per_mole
FORCE = ENERGY / unit.nanometer


def system_data(name):
    if name == "periodic_chain5":
        top = app.AmberPrmtopFile(str(DATA / (name + ".prmtop")))
        coords = app.AmberInpcrdFile(str(DATA / (name + ".inpcrd")))
    else:
        coords = app.GromacsGroFile(str(DATA / (name + ".gro")))
        top = app.GromacsTopFile(
            str(DATA / (name + ".top")), includeDir=str(DATA), periodicBoxVectors=coords.getPeriodicBoxVectors()
        )
    system = top.createSystem(
        nonbondedMethod=app.Ewald,
        nonbondedCutoff=CUTOFF * unit.nanometer,
        ewaldErrorTolerance=TOL,
        constraints=None,
        rigidWater=False,
        removeCMMotion=False,
    )
    assert system.getNumConstraints() == 0
    (nonbonded,) = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    nonbonded.setUseDispersionCorrection(False)
    nonbonded.setReciprocalSpaceForceGroup(1)
    xyz = np.asarray(coords.positions.value_in_unit(unit.nanometer))
    box = np.asarray([v.value_in_unit(unit.nanometer) for v in system.getDefaultPeriodicBoxVectors()])
    np.testing.assert_allclose(box, np.diag(BOX), rtol=0, atol=1e-14)
    return system, nonbonded, xyz


def reciprocal(xyz, charges, limit):
    # Full +/- integer cube at fixed fractional coordinates. Under affine strain
    # the phase is invariant. Only the volume and inverse lattice change.
    grid = np.arange(-limit, limit + 1)
    indices = np.stack(np.meshgrid(grid, grid, grid), axis=-1).reshape(-1, 3)
    wave = indices[np.any(indices, axis=1)] * (2 * np.pi / BOX)
    squared = np.sum(wave**2, axis=1)
    density = np.exp(1j * (wave @ xyz.T)) @ charges
    weights = (
        2 * np.pi * COULOMB / np.prod(BOX) * np.exp(-squared / (4 * ALPHA**2)) * abs(density) ** 2 / squared
    )
    self_term = -COULOMB * ALPHA / math.sqrt(math.pi) * (charges @ charges)
    factor = weights * (2 / squared + 1 / (2 * ALPHA**2))
    tensor = (wave.T * factor) @ wave - np.eye(3) * weights.sum()
    return weights.sum() + self_term, tensor


def direct_tensor(nonbonded, xyz, forces, params):
    # The input molecules are whole. Only ordinary pairs can cross a periodic face.
    # Replace the raw separation in -sum x_i F_i by the pair's minimum image.
    tensor = -xyz.T @ forces
    exceptions = {
        tuple(sorted(nonbonded.getExceptionParameters(i)[:2])) for i in range(nonbonded.getNumExceptions())
    }
    for i, (qi, si, ei) in enumerate(params):
        for j, (qj, sj, ej) in enumerate(params[:i]):
            raw = xyz[i] - xyz[j]
            shift = BOX * np.rint(raw / BOX)
            if not np.any(shift):
                continue
            assert (j, i) not in exceptions
            d = raw - shift
            r = np.linalg.norm(d)
            assert abs(r - CUTOFF) > 1e-4
            if r < CUTOFF:
                power = ((si + sj) / (2 * r)) ** 6
                lj = 24 * math.sqrt(ei * ej) * power * (2 * power - 1)
                ar = ALPHA * r
                coul = COULOMB * qi * qj / r * (math.erfc(ar) + 2 * ar * math.exp(-(ar**2)) / math.sqrt(math.pi))
                tensor += np.outer(shift, d) * ((lj + coul) / r**2)
    return tensor


def diagonal(context, xyz, step):
    # Keep one context so that alpha and the reciprocal mode bounds remain fixed.
    def energy(box):
        context.setPeriodicBoxVectors(*np.diag(box))
        context.setPositions(xyz * (box / BOX))
        return context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(ENERGY)

    return np.array([(energy(BOX + d) - energy(BOX - d)) / (2 * step) for d in step * np.diag(BOX)])


def single_point(name):
    system, nonbonded, xyz = system_data(name)
    context = mm.Context(system, mm.VerletIntegrator(0.00025), mm.Platform.getPlatformByName("Reference"))
    context.setPositions(xyz)
    state = context.getState(getEnergy=True, getForces=True)
    direct = context.getState(getForces=True, groups={0}).getForces(asNumpy=True).value_in_unit(FORCE)
    params = np.array(
        [
            [v.value_in_unit_system(unit.md_unit_system) for v in nonbonded.getParticleParameters(i)]
            for i in range(len(xyz))
        ]
    )
    # The Reference platform uses an exclusive upper bound of 15 for these boxes.
    observed = context.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(ENERGY)
    reciprocal_energy, reciprocal_tensor = reciprocal(xyz, params[:, 0], 14)
    np.testing.assert_allclose(reciprocal_energy, observed, atol=1e-9, rtol=0)
    tensor = direct_tensor(nonbonded, xyz, direct, params) + reciprocal_tensor
    coarse = diagonal(context, xyz, 2e-5)
    fine = diagonal(context, xyz, 1e-5)
    extrapolated = (4 * fine - coarse) / 3
    print(name, "OpenMM diagonal FD residual", np.max(abs(np.diag(tensor) - extrapolated)), flush=True)
    np.testing.assert_allclose(np.diag(tensor), extrapolated, atol=2e-6, rtol=0)
    return dict(
        position_nm=xyz.ravel().tolist(),
        energy=state.getPotentialEnergy().value_in_unit(ENERGY),
        force=state.getForces(asNumpy=True).value_in_unit(FORCE).ravel().tolist(),
        virial=tensor.ravel().tolist(),
    )


def reference(name, codata_units=False):
    system, _, xyz = system_data(name)
    # Compare the same two half-drifts and two half-kicks, including step zero.
    scale = 1.0
    if codata_units:
        scale = ELECTRON_MASS_U * (BOHR_NM * 1000 / ATOMIC_TIME_FS) ** 2 / HARTREE_KJ_MOL
    integrator = mm.CustomIntegrator(0.25 * unit.femtosecond)
    integrator.addGlobalVariable("scale", scale)
    integrator.addComputePerDof("v", "v+0.5*dt*scale*f/m")
    integrator.addComputePerDof("x", "x+0.5*dt*v")
    integrator.addComputePerDof("x", "x+0.5*dt*v")
    integrator.addComputePerDof("v", "v+0.5*dt*scale*f/m")
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName("Reference"))
    context.setPositions(xyz)
    context.setVelocities(np.zeros_like(xyz))
    mass = [system.getParticleMass(i).value_in_unit(unit.amu) for i in range(len(xyz))]
    data = dict(position=[], force=[], potential=[], total=[])
    for step in range(101):
        if step:
            integrator.step(1)
        state = context.getState(getPositions=True, getForces=True, getEnergy=True)
        data["position"].append(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        data["force"].append(state.getForces(asNumpy=True).value_in_unit(FORCE))
        energy = state.getPotentialEnergy().value_in_unit(ENERGY)
        data["potential"].append(energy)
        data["total"].append(energy + state.getKineticEnergy().value_in_unit(ENERGY) / scale)
    return dict(mass=np.array(mass), **{k: np.array(v) for k, v in data.items()})


def screening_error(r):
    """Cubic Hermite value and radial derivative errors for erfc(alpha*r)."""
    h = CUTOFF / 1024
    left = math.floor(r / h) * h
    t = (r - left) / h

    def value(x):
        return math.erfc(ALPHA * x)

    def slope(x):
        return -2 * ALPHA / math.sqrt(math.pi) * math.exp(-((ALPHA * x) ** 2))

    a = value(left)
    b = value(left + h)
    da = slope(left) * h
    db = slope(left + h) * h
    # Evaluate the four Hermite basis functions independently of the production Horner form.
    y = (1 + 2 * t) * (1 - t) ** 2 * a + t * (1 - t) ** 2 * da + (3 - 2 * t) * t**2 * b + (t - 1) * t**2 * db
    dy = (6 * t * (t - 1) * (a - b) + (1 - t) * (1 - 3 * t) * da + t * (3 * t - 2) * db) / h
    return y - value(r), dy - slope(r)


def electrostatic_errors(name):
    """Predict the effect of the Coulomb scale and cubic interpolation separately."""
    system, nb, xyz = system_data(name)
    # An electrostatics-only reference includes the scaled 1-4 terms and exclusions.
    for index in reversed(range(system.getNumForces())):
        if not isinstance(system.getForce(index), mm.NonbondedForce):
            system.removeForce(index)
    nb = system.getForce(0)
    charges = []
    for i in range(len(xyz)):
        q, sigma, _ = nb.getParticleParameters(i)
        charges.append(q.value_in_unit(unit.elementary_charge))
        nb.setParticleParameters(i, q, sigma, 0)
    excluded = set()
    for index in range(nb.getNumExceptions()):
        i, j, qq, sigma, _ = nb.getExceptionParameters(index)
        excluded.add(tuple(sorted((i, j))))
        nb.setExceptionParameters(index, i, j, qq, sigma, 0)

    context = mm.Context(system, mm.VerletIntegrator(0.00025), mm.Platform.getPlatformByName("Reference"))
    context.setPositions(xyz)
    state = context.getState(getEnergy=True, getForces=True)
    constant = HARTREE_KJ_MOL * BOHR_NM
    ratio = constant / COULOMB - 1
    energy = ratio * state.getPotentialEnergy().value_in_unit(ENERGY)
    forces = ratio * state.getForces(asNumpy=True).value_in_unit(FORCE)

    direct = context.getState(getForces=True, groups={0}).getForces(asNumpy=True).value_in_unit(FORCE)
    params = [(q, 0.0, 0.0) for q in charges]
    _, tensor = reciprocal(xyz, np.array(charges), 14)
    coulomb_tensor = ratio * (direct_tensor(nb, xyz, direct, params) + tensor)

    interpolation = 0.0
    correction = np.zeros_like(xyz)
    correction_tensor = np.zeros((3, 3))
    for i, qi in enumerate(charges):
        for j, qj in enumerate(charges[:i]):
            d = xyz[i] - xyz[j]
            d -= BOX * np.rint(d / BOX)
            r = np.linalg.norm(d)
            if r >= CUTOFF or (j, i) in excluded:
                continue
            dy, ds = screening_error(r)
            qq = constant * qi * qj
            interpolation += qq * dy / r
            force = qq * (dy / r - ds) * d / r**2
            correction[i] += force
            correction[j] -= force
            correction_tensor -= np.outer(d, force)
    return (energy, forces.ravel(), coulomb_tensor.ravel()), (
        interpolation,
        correction.ravel(),
        correction_tensor.ravel(),
    )


def chain_mixing_error():
    """Ordinary unlike pairs in periodic_chain5, excluding the explicit 1-4 exceptions."""
    system, nb, xyz = system_data("periodic_chain5")
    params = [nb.getParticleParameters(i) for i in range(system.getNumParticles())]
    excluded = {tuple(sorted(nb.getExceptionParameters(k)[:2])) for k in range(nb.getNumExceptions())}
    # Entry 2 in each triangular AMBER table is the CT/CM cross coefficient.
    text = (DATA / "periodic_chain5.prmtop").read_text()

    def cross_term(flag):
        values = text.split("%FLAG LENNARD_JONES_" + flag)[1].splitlines()[2]
        return float(values.split()[1])

    c12 = cross_term("ACOEF") * 4.184e-12
    c6 = cross_term("BCOEF") * 4.184e-6
    energy = 0.0
    force = np.zeros_like(xyz)
    tensor = np.zeros((3, 3))
    for i, (_, si, ei) in enumerate(params):
        for j, (_, sj, ej) in enumerate(params[:i]):
            if si == sj or (j, i) in excluded:
                continue
            d = xyz[i] - xyz[j]
            d -= BOX * np.rint(d / BOX)
            r = np.linalg.norm(d)
            if r >= CUTOFF:
                continue
            sigma = (si + sj).value_in_unit(unit.nanometer) / 2
            epsilon = math.sqrt(ei.value_in_unit(ENERGY) * ej.value_in_unit(ENERGY))
            a = (c12 - 4 * epsilon * sigma**12) / r**12
            b = (c6 - 4 * epsilon * sigma**6) / r**6
            energy += a - b
            pair = (12 * a - 6 * b) * d / r**2
            force[i] += pair
            force[j] -= pair
            tensor -= np.outer(d, pair)
    return energy, force.ravel(), tensor.ravel()
