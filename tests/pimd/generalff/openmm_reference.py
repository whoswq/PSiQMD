"""Generate the independent periodic NVE reference offline with OpenMM."""

import argparse
import math
from pathlib import Path

import numpy as np
import openmm
from openmm import app, unit


def generate(output):
    data = Path(__file__).resolve().parent / "data"
    topology = data / "periodic_chain5.prmtop"
    coordinates = data / "periodic_chain5.inpcrd"
    cutoff_ang = 8.0
    tolerance = 1e-8
    dt_fs = 0.25
    nsteps = 100

    amber = app.AmberPrmtopFile(str(topology))
    initial = app.AmberInpcrdFile(str(coordinates))
    system = amber.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=cutoff_ang * unit.angstrom,
                                ewaldErrorTolerance=tolerance, constraints=None, rigidWater=False,
                                removeCMMotion=False)
    for force in system.getForces():
        if isinstance(force, openmm.NonbondedForce):
            force.setUseDispersionCorrection(False)

    # Velocity Verlet at integer times. OpenMM's VerletIntegrator staggers velocities by half a step.
    integrator = openmm.CustomIntegrator(dt_fs * unit.femtosecond)
    integrator.addUpdateContextState()
    integrator.addComputePerDof("v", "v+0.5*dt*f/m")
    integrator.addComputePerDof("x", "x+dt*v")
    integrator.addComputePerDof("v", "v+0.5*dt*f/m")
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(initial.positions)
    natom = system.getNumParticles()
    context.setVelocities(np.zeros((natom, 3)) * unit.nanometer / unit.picosecond)

    positions = np.empty((nsteps + 1, natom, 3))
    potential = np.empty(nsteps + 1)
    total = np.empty(nsteps + 1)
    for step in range(nsteps + 1):
        if step:
            integrator.step(1)
        state = context.getState(getPositions=True, getEnergy=True)
        positions[step] = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        energy = state.getPotentialEnergy()
        potential[step] = energy.value_in_unit(unit.kilojoule_per_mole)
        total[step] = (energy + state.getKineticEnergy()).value_in_unit(unit.kilojoule_per_mole)

    masses = [system.getParticleMass(i).value_in_unit(unit.amu) for i in range(natom)]
    box = initial.boxVectors.value_in_unit(unit.nanometer)
    with output.open("xb") as stream:
        np.savez_compressed(stream, positions_nm=positions, pe_kj=potential, etot_kj=total, mass_amu=masses,
                            dt_fs=dt_fs, nsteps=nsteps, natom=natom, periodic=True, box_nm=np.diag(box),
                            cutoff_ang=cutoff_ang, alpha_per_ang=math.sqrt(-math.log(2 * tolerance)) / cutoff_ang,
                            ewald_tol=tolerance, prmtop=topology.name, inpcrd=coordinates.name,
                            openmm_version=openmm.__version__)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new NPZ file for comparison with the archived data")
    generate(parser.parse_args().output)
