"""OpenMM Reference against an independent AMBER context and an analytic PDB bond."""

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import h5py
import numpy as np
from numpy.testing import assert_allclose

EXE = Path(sys.argv[1]).resolve()
ROOT = Path(sys.argv[2]).resolve()
sys.path.insert(0, str(ROOT / "tests/pimd/generalff"))
from codata2022 import BOHR_NM, ELECTRON_MASS_U, HARTREE_KJ_MOL

GUIDE = ROOT / "docs/modules/pimd/doc_guide/examples"
EXAMPLE = json.loads((GUIDE / "python/openmm-md.json").read_text())
for field in ("input_prmtop", "input_inpcrd"):
    EXAMPLE["model"][field] = str(ROOT / EXAMPLE["model"][field])


def run(case, target, error=None):
    path = target.with_suffix(".json")
    path.write_text(json.dumps(case))
    result = subprocess.run([EXE, "-p", path, "-d", target], cwd=target.parent,
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
    if error:
        assert result.returncode > 0 and error.lower() in result.stdout.lower(), result.stdout
        assert not list(target.glob("*.h5*")), result.stdout
        return
    assert result.returncode == 0 and "completed" in result.stdout, result.stdout
    with h5py.File(target / "trajectory_000000.h5") as file:
        steps = case["control"]["nstep"]
        assert file.attrs["valid_frame_count"] == file.attrs["valid_sample_count"] == steps + 1
        assert file.attrs["last_sample_step"] == file.attrs["last_frame_step"] == steps
        data = {name: values[:] for name, values in file.items()}
        assert all(np.isfinite(value).all() for value in data.values())
        return json.loads(file.attrs["definition"]), data


def check_amber(directory):
    import openmm as mm
    from openmm import app, unit

    definition, data = run(EXAMPLE, directory / "amber")
    settings = EXAMPLE["model"]
    topology = app.AmberPrmtopFile(settings["input_prmtop"])
    coords = app.AmberInpcrdFile(settings["input_inpcrd"])
    system = topology.createSystem(nonbondedMethod=app.Ewald, nonbondedCutoff=8 * unit.angstrom,
                                   constraints=None, rigidWater=False)
    context = mm.Context(system, mm.VerletIntegrator(1 * unit.femtosecond),
                         mm.Platform.getPlatformByName("Reference"))
    initial = np.array(coords.positions.value_in_unit(unit.nanometer)).ravel() / BOHR_NM
    assert_allclose(initial, data["position"][0], rtol=2e-14)
    assert_allclose(definition["cell"], (np.eye(3) * 2 / BOHR_NM).ravel(), atol=1e-13)
    mass = [system.getParticleMass(i).value_in_unit(unit.amu) for i in range(system.getNumParticles())]
    assert_allclose(definition["system"]["physical_mass"], np.repeat(mass, 3) / ELECTRON_MASS_U, rtol=2e-14)
    assert definition["model"]["openmm_version"] == mm.__version__
    for index, x in enumerate(data["position"]):
        context.setPositions(x.reshape(-1, 3) * BOHR_NM * unit.nanometer)
        state = context.getState(getEnergy=True, getForces=True)
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
        assert_allclose(data["potential_energy"][index], energy / HARTREE_KJ_MOL, rtol=2e-12, atol=2e-13)
        assert_allclose(data["gradient"][index], -forces.ravel() * BOHR_NM / HARTREE_KJ_MOL,
                        rtol=2e-12, atol=2e-13)

    def energy_at(offset):
        x = initial.copy()
        x[0] += offset
        context.setPositions(x.reshape(-1, 3) * BOHR_NM * unit.nanometer)
        return context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

    for step in (1e-5, 5e-6):
        difference = (energy_at(step) - energy_at(-step)) / (2 * step * HARTREE_KJ_MOL)
        assert_allclose(difference, data["gradient"][0, 0], atol=1e-7, rtol=0)
    npt = json.loads((GUIDE / "generalff-npt.json").read_text())
    npt.update(system=EXAMPLE["system"], model=EXAMPLE["model"])
    run(npt, directory / "npt", "NPT requires")
    invalid = deepcopy(EXAMPLE)
    invalid["model"]["input_type"] = "#gromacs"
    run(invalid, directory / "format", "supports only")
    invalid = deepcopy(EXAMPLE)
    invalid["model"]["platform"] = "missing_platform"
    run(invalid, directory / "platform", "missing_platform")
    # Without explicit atomic numbers OpenMM can still assign elements from names.
    prmtop = Path(settings["input_prmtop"]).read_text()
    stripped = directory / "no-numbers.prmtop"
    stripped.write_text(prmtop[:prmtop.index("%FLAG ATOMIC_NUMBER")] + prmtop[prmtop.index("%FLAG MASS"):])
    guessed = deepcopy(EXAMPLE)
    guessed["model"]["input_prmtop"] = str(stripped)
    original, _ = run(guessed, directory / "amber-defaults")
    assert original["system"]["physical_mass"] == definition["system"]["physical_mass"]
    guessed["system"]["isotopes"] = ["13C"] * len(mass)
    run(guessed, directory / "amber-unknown", "missing topology atomic number")


def check_pdb(directory):
    pdb = directory / "bond.pdb"
    pdb.write_text("""CRYST1   20.000   22.000   24.000  90.00  90.00  80.00 P 1           1
HETATM    1  O   MOL A   1       1.000   0.000   0.000  1.00  0.00           O
HETATM    2  H   MOL A   1       2.400   0.000   0.000  1.00  0.00           H
CONECT    1    2
END
""")
    atoms = directory / "types.xml"
    atoms.write_text("""<ForceField><AtomTypes>
<Type name="O" class="O" element="O" mass="16"/>
<Type name="H" class="H" element="H" mass="1"/>
</AtomTypes><Residues><Residue name="MOL">
<Atom name="O" type="O"/><Atom name="H" type="H"/>
<Bond atomName1="O" atomName2="H"/></Residue></Residues></ForceField>
""")
    terms = directory / "potential.xml"
    terms.write_text("""<ForceField><HarmonicBondForce>
<Bond class1="O" class2="H" length="0.1" k="400"/></HarmonicBondForce>
<NonbondedForce coulomb14scale="0.5" lj14scale="0.5">
<Atom type="O" charge="0" sigma="0.1" epsilon="0"/>
<Atom type="H" charge="0" sigma="0.1" epsilon="0"/>
</NonbondedForce></ForceField>
""")
    case = deepcopy(EXAMPLE)
    case["model"] = dict(type="pyopenmm", input_type="#pdb", input_pdb=str(pdb),
                         input_xml=f"{atoms}, {terms}", platform="Reference", nbdMethod="NoCutoff")
    definition, result = run(case, directory / "bond")
    assert definition["system"]["bonds"] == [[0, 1]]
    assert definition["system"]["atom_types"] == ["O", "H"]
    assert "cell" not in definition
    expected = 0.5 * 400 * 0.04**2 / HARTREE_KJ_MOL
    gradient = np.array([-16, 0, 0, 16, 0, 0]) * BOHR_NM / HARTREE_KJ_MOL
    assert_allclose(result["potential_energy"][0], expected, rtol=1e-12)
    assert_allclose(result["gradient"][0], gradient, rtol=1e-12)
    case["model"].update(nbdMethod="CutoffPeriodic", nbdCutoff=0.7)
    definition, periodic = run(case, directory / "skew")
    angle = np.deg2rad(80)
    h = np.array([[2, 2.2 * np.cos(angle), 0], [0, 2.2 * np.sin(angle), 0], [0, 0, 2.4]])
    assert_allclose(definition["cell"], h.ravel() / BOHR_NM, atol=1e-13, rtol=1e-13)
    assert_allclose(periodic["gradient"][0], gradient, rtol=1e-12)
    case["model"].update(minimize=True)
    _, minimized = run(case, directory / "minimized")
    assert minimized["potential_energy"][0] < expected
    path = json.loads((GUIDE / "water-pimd.json").read_text())
    (directory / "isotopes.txt").write_text("16O 2H\n")
    path.update(system=dict(case["system"], isotope_file="isotopes.txt"), model=case["model"])
    path["model"].update(minimize=False)
    definition, beads = run(path, directory / "path")
    expected_mass = np.repeat([15.99491461957, 2.01410177812], 3) / ELECTRON_MASS_U
    assert_allclose(definition["system"]["physical_mass"], expected_mass, rtol=2e-14)
    assert_allclose(beads["gradient"][0], np.tile(gradient, (4, 1)), rtol=1e-12)
    pdb.write_text("\n".join(line[:76] for line in pdb.read_text().splitlines()) + "\n")
    run(case, directory / "pdb-defaults")
    run(path, directory / "pdb-unknown", "missing topology atomic number")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as temp:
        directory = Path(temp)
        # A stale helper in the launch directory must never shadow the embedded bridge.
        (directory / "interf_pyopenmm.py").write_text("raise RuntimeError('stale helper')\n")
        try:
            import openmm
        except ModuleNotFoundError as exc:
            if exc.name != "openmm":
                raise
            run(EXAMPLE, directory / "missing", "No module named 'openmm'")
            sys.exit(77)
        check_amber(directory)
        check_pdb(directory)
