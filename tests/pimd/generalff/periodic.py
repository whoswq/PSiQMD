"""Run the documented periodic examples and compare NVE frames and NVT replay."""

from copy import deepcopy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import h5py
import numpy as np

from codata2022 import ATOMIC_TIME_FS, BOHR_NM, ELECTRON_MASS_U, HARTREE_KJ_MOL


EXE = sys.argv[1]
ROOT = Path(sys.argv[2])
PME = sys.argv[3] == "1"
DATA = ROOT / "tests/pimd/generalff/data"
EXAMPLES = ROOT / "docs/modules/pimd/doc_guide/examples"
FIELDS = ("position", "momentum", "gradient", "potential_energy", "kinetic_energy", "total_energy")


def run(case, output, mode="no_para", error=None, box_nm=(2, 2, 2), **env):
    path = output.with_suffix(".json")
    path.write_text(json.dumps(case))
    command = [EXE]
    if mode != "no_para":
        split = sys.argv.index("--", 6)
        command = [*sys.argv[4:6], "4", *sys.argv[6:split], EXE, *sys.argv[split + 1:]]
    command.extend(["-p", str(path), "-d", str(output), "-para_flag=" + mode])
    result = subprocess.run(command, cwd=ROOT, env={**os.environ, **env}, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=40)
    if error:
        assert result.returncode > 0 and error in result.stdout, result.stdout
        assert "Classical MD completed" not in result.stdout
        assert not list(output.glob("checkpoint_*.h5"))
        return
    assert result.returncode == 0 and "Classical MD completed" in result.stdout, result.stdout
    assert len(list(output.glob("trajectory_*.h5"))) == case["control"]["ntraj"]
    for i in range(case["control"]["ntraj"]):
        with h5py.File(output / f"trajectory_{i:06d}.h5") as f:
            steps = np.arange(case["control"]["nstep"] + 1)
            assert f.attrs["trajectory_id"] == i
            for kind in ("sample", "frame"):
                assert f.attrs[f"valid_{kind}_count"] == steps.size
                np.testing.assert_array_equal(f[kind + "_step"][:], steps)
            definition = json.loads(f.attrs["definition"])
            expected = np.diag(box_nm) if np.ndim(box_nm) == 1 else np.asarray(box_nm)
            np.testing.assert_allclose(np.reshape(definition["cell"], (3, 3)),
                                       expected / BOHR_NM, rtol=1e-14)
            for field in FIELDS:
                assert np.isfinite(f[field][:]).all(), field
            with h5py.File(output / f"checkpoint_{i:06d}.h5") as saved:
                assert saved.attrs["definition"] == f.attrs["definition"]
                assert saved.attrs["step"] == steps[-1]


def compare_openmm(output, potential_tol, total_tol):
    with np.load(DATA / "periodic_chain5.nve.npz") as ref, h5py.File(output / "trajectory_000000.h5") as f:
        assert ref["nsteps"] == 100 and ref["dt_fs"] == 0.25
        definition = json.loads(f.attrs["definition"])
        model = definition["model"]
        assert model["ewald_kmax"] == 14 and not model["dispersion_correction"]
        np.testing.assert_allclose(model["ewald_alpha_per_bohr"], ref["alpha_per_ang"] * 10 * BOHR_NM,
                                   atol=1e-15, rtol=0)
        np.testing.assert_allclose(model["r_cutoff"] * BOHR_NM * 10, ref["cutoff_ang"], atol=1e-14, rtol=0)
        assert definition["solver"]["integrator"] == "velocity_verlet"
        np.testing.assert_allclose(f["time"][:] * ATOMIC_TIME_FS, np.arange(101) * ref["dt_fs"],
                                   atol=1e-12, rtol=0)
        np.testing.assert_array_equal(f["momentum"][0], 0)
        mass = np.asarray(definition["system"]["physical_mass"]) * ELECTRON_MASS_U
        np.testing.assert_allclose(mass, np.repeat(ref["mass_amu"], 3), atol=1e-12, rtol=0)
        np.testing.assert_allclose(f["position"][:].reshape(-1, 40, 3) * BOHR_NM,
                                   ref["positions_nm"], atol=1e-8, rtol=0)
        np.testing.assert_allclose(f["potential_energy"][:] * HARTREE_KJ_MOL, ref["pe_kj"], atol=potential_tol, rtol=0)
        np.testing.assert_allclose(f["total_energy"][:] * HARTREE_KJ_MOL, ref["etot_kj"], atol=total_tol, rtol=0)


def check_nve(case, root):
    run(case, root / "nve")
    compare_openmm(root / "nve", potential_tol=2e-7, total_tol=1e-7)

    # An explicit cell may repeat the imported geometry but cannot change it.
    explicit = deepcopy(case)
    explicit["control"]["nstep"] = 1
    explicit["initialization"]["cell"] = (np.eye(3) * 2 / BOHR_NM).ravel().tolist()
    run(explicit, root / "explicit")
    explicit["initialization"]["cell"][1] = 1e-12
    run(explicit, root / "mismatch", error="initialization.cell must match")

    # A negative atom offset carries a flag only in dihedral fields three and four.
    invalid = deepcopy(case)
    prmtop = root / "negative_offset.prmtop"
    lines = (DATA / "periodic_chain5.prmtop").read_text().splitlines()
    row = lines.index("%FLAG BONDS_WITHOUT_HYDROGEN") + 2
    lines[row] = lines[row][:8] + "      -3" + lines[row][16:]
    prmtop.write_text("\n".join(lines) + "\n")
    invalid["model"]["input_prmtop"] = str(prmtop)
    run(invalid, root / "offset", error="invalid AMBER atom offset")

    check_cells(case, root)

    mesh = deepcopy(case)
    mesh["model"]["electrostatics_backend"] = "pme"
    run(mesh, root / "mesh", error=None if PME else "PSIPIMD_ENABLE_HELPME")
    if PME:
        for grid, order, pe_tol, total_tol in [(48, 7, 1e-4, 1e-4), (64, 8, 1e-5, 1e-6)]:
            mesh["model"].update(helpme_grid_a=grid, helpme_grid_b=grid, helpme_grid_c=grid,
                                 helpme_spline_order=order)
            output = root / f"mesh_{grid}"
            run(mesh, output)
            compare_openmm(output, potential_tol=pe_tol, total_tol=total_tol)
        mesh["model"]["helpme_threads"] = 2
        run(mesh, root / "threads", error="helpme_threads", OMP_THREAD_LIMIT="1")


def check_cells(case, root):
    """Read complete cell records and check the matrix written by the solver."""
    tilted = deepcopy(case)
    tilted["control"]["nstep"] = 2
    gro = root / "tilted.gro"
    gro.write_text((DATA / "periodic_chain5.gro").read_text().rstrip() + " 0.1 0.2 0.3 0.4 0.5 0.6\n")
    tilted["model"] = dict(type="generalff", input_format="gromacs", input_top=str(DATA / "periodic_chain5.top"),
                           input_gro=str(gro), r_cutoff="8 angstrom")
    run(tilted, root / "tilted", box_nm=[[2, .3, .5], [.1, 2, .6], [.2, .4, 2]])
    top = root / "broken.top"
    top.write_text((DATA / "periodic_chain5.top").read_text().replace("[ bonds ]", "[ constraints ]"))
    tilted["model"]["input_top"] = str(top)
    run(tilted, root / "constraints", error="constraints")

    # Recover the Cartesian columns from the independent Gram matrix of
    # lengths and opposite angles using Cholesky factorization.
    amber = deepcopy(case)
    amber["control"]["nstep"] = 2
    inpcrd = root / "angled.inpcrd"
    prefix = (DATA / "periodic_chain5.inpcrd").read_text().rsplit("\n", 2)[0]
    inpcrd.write_text(prefix + "\n20 21 22 78 102 85\n")
    amber["model"]["input_inpcrd"] = str(inpcrd)
    lengths = np.array([2, 2.1, 2.2])
    angles = [[0, 85, 102], [85, 0, 78], [102, 78, 0]]
    gram = np.outer(lengths, lengths) * np.cos(np.deg2rad(angles))
    run(amber, root / "angled", box_nm=np.linalg.cholesky(gram).T)
    inpcrd.write_text(prefix + "\n20 21 22 10 10 150\n")
    run(amber, root / "impossible", error="inconsistent AMBER cell angles")


def check_dense_pairs(case, root):
    """Compare segmented neighbor rows with a direct sum for 512 uncharged LJ sites."""
    top = root / "dense.top"
    top.write_text("""[ defaults ]
1 2 yes 1 1
[ atomtypes ]
X 12 0 A 0.100 0.4
[ moleculetype ]
MOL 0
[ atoms ]
1 X 1 MOL X 1
[ molecules ]
MOL 512
""")
    # Place a dense cluster across the box boundary. Interior atoms exceed 256 neighbors.
    xyz = np.indices((8, 8, 8)).reshape(3, -1).T * 0.111
    box = np.array([2.0, 2.5, 3.0])
    xyz = (xyz + box - 0.38) % box
    gro = root / "dense.gro"
    with gro.open("w") as stream:
        stream.write("Dense Lennard-Jones cluster\n512\n")
        for i, (x, y, z) in enumerate(xyz, 1):
            stream.write(f"{i:5d}MOL      X{i:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n")
        stream.write(" ".join(map(str, box)) + "\n")
    case["model"] = dict(type="generalff", input_format="gromacs", input_top=str(top), input_gro=str(gro),
                         r_cutoff="8 angstrom", dispersion_correction=False, ewald_kmax=1)
    case["control"]["nstep"] = 2
    run(case, root / "dense", box_nm=box)

    # Direct minimum-image LJ energy and positive derivative in kJ/mol and nm.
    i, j = np.triu_indices(len(xyz), 1)
    with h5py.File(root / "dense/trajectory_000000.h5") as f:
        for frame, position in enumerate(f["position"]):
            coords = position.reshape(-1, 3) * BOHR_NM
            d = coords[i] - coords[j]
            d -= box * np.rint(d / box)
            r2 = np.sum(d * d, axis=1)
            u = np.where(r2 < 0.8**2, (0.1**2 / r2)**3, 0)
            energy = 4 * 0.4 * np.sum(u * (u - 1))
            pair = (24 * 0.4 * u * (1 - 2 * u) / r2)[:, None] * d
            gradient = np.zeros_like(coords)
            np.add.at(gradient, i, pair)
            np.add.at(gradient, j, -pair)
            np.testing.assert_allclose(f["potential_energy"][frame] * HARTREE_KJ_MOL, energy,
                                       atol=1e-8, rtol=0)
            np.testing.assert_allclose(f["gradient"][frame] * HARTREE_KJ_MOL / BOHR_NM,
                                       gradient.ravel(), atol=1e-8, rtol=0)


def check_nvt(case, root, mpi):
    assert case["model"] == json.loads((EXAMPLES / "generalff-nve.json").read_text())["model"]
    case["control"]["ntraj"] = 3 if mpi else 1
    assert case["control"]["nstep"] == 100
    half = case["control"]["nstep"] // 2
    run(case, root / "full")
    split = deepcopy(case)
    split["control"]["nstep"] = half
    if mpi:
        split["parallel"] = {"ranks_per_trajectory": 2}
    mode = "hybrid_para" if mpi else "no_para"
    run(split, root / "first", mode)
    split.pop("initialization")
    split.pop("parallel", None)
    split["restart"] = {"file": str(root / "first"), "restore_rng": True}
    run(split, root / "second", "calc_para" if mpi else "no_para")
    for i in range(case["control"]["ntraj"]):
        path = f"trajectory_{i:06d}.h5"
        with h5py.File(root / "full" / path) as full, h5py.File(root / "second" / path) as second:
            for field in FIELDS:
                np.testing.assert_allclose(full[field][half:], second[field][:], atol=1e-11, rtol=1e-11)
        path = f"checkpoint_{i:06d}.h5"
        with h5py.File(root / "full" / path) as full, h5py.File(root / "second" / path) as second:
            np.testing.assert_array_equal(full["rng_state"][:], second["rng_state"][:])
    if mpi:
        return
    frame = root / "first/trajectory_000000.h5"
    split["restart"] = {"file": str(frame)}
    run(split, root / "frame")
    with h5py.File(frame) as source, h5py.File(root / "frame/trajectory_000000.h5") as imported:
        np.testing.assert_array_equal(source["position"][-1], imported["position"][0])
    for field in ("cell", "bonds"):
        source = root / (field + ".h5")
        source.write_bytes((root / "first/checkpoint_000000.h5").read_bytes())
        with h5py.File(source, "r+") as f:
            definition = json.loads(f.attrs["definition"])
            if field == "cell":
                # Read the stored atomic-unit cell even when the reference uses another conversion.
                del f.attrs["physical_constants"]
                definition["cell"] = (np.eye(3) * (20 / 0.52917721042605914)).ravel().tolist()
            else:
                definition["system"]["bonds"].pop()
            f.attrs.modify("definition", json.dumps(definition))
        split["restart"]["file"] = str(source)
        run(split, root / ("changed_" + field), box_nm=np.asarray(definition["cell"]).reshape(3, 3) * BOHR_NM)
    # The target force field supplies its own bonded interactions.
    with h5py.File(root / "bonds.h5") as old, h5py.File(root / "changed_bonds/trajectory_000000.h5") as imported:
        for field in ("position", "momentum"):
            np.testing.assert_array_equal(imported[field][0], old[field][:])


with tempfile.TemporaryDirectory() as directory:
    mpi = len(sys.argv) > 4
    if not mpi:
        nve = json.loads((EXAMPLES / "generalff-nve.json").read_text())
        check_nve(nve, Path(directory))
        check_dense_pairs(nve, Path(directory))
    check_nvt(json.loads((EXAMPLES / "generalff-nvt.json").read_text()), Path(directory), mpi)
