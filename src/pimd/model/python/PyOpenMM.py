"""Fixed-cell energy and gradient evaluation using one rank-local OpenMM context."""

import json

import numpy as np
import openmm as mm
from openmm import app, unit


def _read_system(settings):
    options = {
        "nonbondedMethod": getattr(app, settings["nbdMethod"]),
        "nonbondedCutoff": settings["nbdCutoff"] * unit.nanometer,
        "constraints": None,
        "rigidWater": False,
    }
    if settings["input_type"] == "#pdb":
        pdb = app.PDBFile(settings["input_pdb"])
        files = [name.strip() for name in settings["input_xml"].split(",")]
        field = app.ForceField(*files)
        return field.createSystem(pdb.topology, **options), pdb.topology, pdb.positions
    coords = app.AmberInpcrdFile(settings["input_inpcrd"])
    top = app.AmberPrmtopFile(settings["input_prmtop"], periodicBoxVectors=coords.boxVectors)
    return top.createSystem(**options), top.topology, coords.positions


def _explicit_elements(settings):
    # OpenMM can infer missing elements from names. Only explicit element data can validate isotope order.
    if settings["input_type"] == "#amber":
        with open(settings["input_prmtop"]) as source:
            return any(line.split() == ["%FLAG", "ATOMIC_NUMBER"] for line in source)
    with open(settings["input_pdb"]) as source:
        for line in source:
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM  ", "HETATM")):
                try:
                    app.element.Element.getBySymbol(line[76:78])
                except KeyError:
                    return False
    return True


class ForceField:
    def __init__(self, parameters, nm_per_bohr, kj_mol_per_hartree, amu_per_electron):
        settings = json.loads(parameters)
        self.nm = nm_per_bohr
        self.kj_mol = kj_mol_per_hartree
        self.version = mm.__version__
        self.system, topology, positions = _read_system(settings)
        count = self.system.getNumParticles()
        if self.system.getNumConstraints() or any(self.system.isVirtualSite(i) for i in range(count)):
            raise ValueError("pyopenmm requires unconstrained real particles")
        mass = [self.system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(count)]
        self.masses = np.repeat(mass, 3) / amu_per_electron
        self.labels = [atom.element.symbol if atom.element else atom.name for atom in topology.atoms()]
        explicit = _explicit_elements(settings)
        self.atomic_numbers = [atom.element.atomic_number if explicit and atom.element else 0 for atom in topology.atoms()]
        self.bonds = [(a.index, b.index) for a, b in topology.bonds()]

        self.cell = np.empty(0)
        if self.system.usesPeriodicBoundaryConditions():
            # OpenMM returns three lattice vectors. PSiQMD stores vectors in columns.
            vectors = self.system.getDefaultPeriodicBoxVectors()
            rows = np.array([v.value_in_unit(unit.nanometer) for v in vectors])
            self.cell = rows.T.ravel() / self.nm

        platform = mm.Platform.getPlatformByName(settings["platform"])
        # A Context requires an integrator. Only PSiQMD advances the state.
        self.context = mm.Context(self.system, mm.VerletIntegrator(0.001 * unit.picosecond), platform)
        self.context.setPositions(positions)
        if settings["minimize"]:
            mm.LocalEnergyMinimizer.minimize(self.context)
        state = self.context.getState(getPositions=True)
        self.position = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer).ravel() / self.nm

    def ensemble_definition(self):
        return mm.XmlSerializer.serialize(self.system)

    def evaluate(self, position, cell, derivatives):
        self.context.setPositions(position.reshape(-1, 3) * self.nm * unit.nanometer)
        state = self.context.getState(getEnergy=True, getForces=derivatives)
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) / self.kj_mol
        gradient = np.empty(0)
        if derivatives:
            force = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
            gradient = -force.ravel() * (self.nm / self.kj_mol)
        return np.array([energy]), gradient, None, None
