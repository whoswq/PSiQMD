"""Independently reconstruct umbrella energies, derivatives and PPI channels from v5."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import tempfile

import h5py
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "md"))
from npt import ARGS, GUIDE, TRAJECTORY, CHECKPOINT, run, restart

BASE = json.loads((GUIDE / "umbrella/nh3-single.json").read_text())
BASE["control"].update(nstep=3)
BASE["solver"]["nbead"] = 3
FIXED = {"type": "single_bead_post_quantization", "bead_index": 2}


def height(x):
    point, a, b, c = x.reshape(4, 3)
    normal = np.cross(b - a, c - a)
    return (point - a) @ normal / np.linalg.norm(normal)


def transfer(x):
    a, b, h = x.reshape(7, 3)[:3]
    return np.linalg.norm(h - a) - np.linalg.norm(h - b)


def twist(x):
    # Project the two end vectors on the plane perpendicular to the central bond.
    a, b, c, d = x.reshape(4, 3)
    axis = c - b
    axis /= np.linalg.norm(axis)
    u, v = a - b, d - c
    u -= (u @ axis) * axis
    v -= (v @ axis) * axis
    return np.arctan2(np.cross(axis, u) @ v, u @ v)


def verify(directory, cv):
    with h5py.File(directory / TRAJECTORY) as f:
        definition = json.loads(f.attrs["definition"])
        solver = definition["solver"]
        beads = solver["nbead"]
        window = solver["umbrella"]
        beta = definition["beta"]
        mass = np.array(definition["system"]["physical_mass"])
        k = window["bias"]["force_constant"]
        z = window["bias"]["center"]
        fixed = "bead_index" in window["placement"]
        assert definition["umbrella"]["schema_version"] == (1 if fixed else 2)
        assert set(definition["estimators"]) <= set(f)
        assert f.attrs["valid_sample_count"] == 4
        assert ("reaction_coordinate" in f) == fixed
        assert ("reaction_coordinate_beads" in f) != fixed
        x = f["position"][:]
        g = f["gradient"][:]
        xi = np.apply_along_axis(cv, 2, x)
        jac = np.empty_like(x)
        for j, shift in enumerate(np.eye(x.shape[2]) * 1e-6):
            jac[:, :, j] = (
                np.apply_along_axis(cv, 2, x + shift) - np.apply_along_axis(cv, 2, x - shift)
            ) / 2e-6
        q = -(jac * g / mass).sum(axis=2)
        contraction = (beta / beads) ** 3 / 24 * (g * g / mass).sum(axis=(1, 2))
        assert_allclose(f["force_contraction"][:], contraction, rtol=2e-12)
        delta = xi - z
        if cv == twist:
            delta = (delta + np.pi) % (2 * np.pi) - np.pi
        components = 0.5 * k * delta**2
        if fixed:
            b = window["placement"]["bead_index"]
            weights = np.zeros_like(xi)
            weights[:, b] = 1
            energy = components[:, b]
            assert_allclose(f["reaction_coordinate"][:], xi[:, b], atol=1e-12)
            assert_allclose(f["ppi_cv_force_projection"][:], q[:, b], atol=2e-12)
        else:
            factors = np.exp(-beta * components)
            weights = factors / factors.sum(axis=1, keepdims=True)
            energy = -np.log(factors.mean(axis=1)) / beta
            assert_allclose(f["reaction_coordinate_beads"][:], xi, atol=1e-12)
            assert_allclose(f["ppi_cv_force_projection_beads"][:], q, atol=2e-12)
            assert_allclose(f["umbrella_effective_bead_count"][:], 1 / (weights**2).sum(axis=1))
            assert_allclose(
                f["umbrella_weight_entropy"][:], -(weights * np.log(weights)).sum(axis=1), atol=1e-12
            )
            assert_allclose(f["umbrella_component_mean_energy"][:], (weights * components).sum(axis=1))
            assert_allclose(f["umbrella_max_bead_weight"][:], weights.max(axis=1))
        assert_allclose(f["umbrella_bias_energy"][:], energy, atol=1e-12)
        assert_allclose(f["biased_potential_energy"][:], f["potential_energy"][:] + energy, atol=1e-12)
        assert_allclose(
            f["sampling_gradient"][:] - g,
            (beads * k * delta * weights)[:, :, None] * jac,
            atol=3e-10,
            rtol=1e-8,
        )


def molecules(root):
    for species, kind, atoms, function in (
        ("nh3", "signed_plane_distance", [0, 1, 2, 3], height),
        ("h2o2", "dihedral", [0, 1, 2, 3], twist),
        ("h5o2", "distance_difference", [0, 1, 2], transfer),
    ):
        case = deepcopy(BASE)
        case["model"]["species"] = "#" + species
        window = case["solver"]["umbrella"]
        window["reaction_coordinate"] = {"type": kind, "atoms": atoms}
        if species == "h2o2":
            window["bias"].update(center="160 deg", force_constant="0.02 hartree/rad^2")
        else:
            window["bias"]["center"] = "-0.1 bohr"
        case["estimators"] = []
        run(case, root / species)
        verify(root / species, function)
        if species == "h2o2":
            ambiguous = deepcopy(case)
            with h5py.File(root / species / TRAJECTORY) as data:
                angle = twist(data["position"][0, 0])
            ambiguous["solver"]["umbrella"]["bias"]["center"] = angle + np.pi
            run(ambiguous, root / "half-period", error="half a period")
        window["placement"] = FIXED
        case["solver"].update(representation="staging", integrator="BAOAB")
        fixed = restart(case, root / species, steps=3, restore=False)
        run(fixed, root / (species + "-fixed"))
        verify(root / (species + "-fixed"), function)
        with h5py.File(root / species / CHECKPOINT) as cp, h5py.File(
            root / (species + "-fixed") / TRAJECTORY
        ) as f:
            assert f["sample_step"][0] == 0
            assert_allclose(f["position"][0], cp["position"][:], atol=1e-13)
    case = deepcopy(BASE)
    case["model"] = {"type": "oho", "variant": "#three_site_collinear_3dof"}
    case["system"] = {"reader": "oho"}
    case["solver"].update(representation="primitive", integrator="OBABO", dt="0.05 fs")
    terms = [
        {"coefficient": c, "coordinate": {"type": "coordinate_component", "coordinate_index": i}}
        for i, c in enumerate([-1, 2, -1])
    ]
    case["solver"]["umbrella"].update(
        coordinate_layout="generalized_coordinates",
        reaction_coordinate={"type": "linear_combination", "terms": terms},
    )
    run(case, root / "oho")
    verify(root / "oho", lambda x: -x[0] + 2 * x[1] - x[2])


def periodic():
    case = json.loads((GUIDE / "generalff-npt.json").read_text())
    case.pop("estimators")
    case["model"]["ewald_kmax"] = 5
    case["barostat"].update(type="isotropic", mode_type="reduced")
    for key in ("measure", "constraint"):
        case["barostat"].pop(key)
    case["solver"] = deepcopy(BASE["solver"])
    case["solver"]["integrator"] = "ODABC"
    case["solver"]["umbrella"].update(reaction_coordinate={"type": "distance", "atoms": [0, 1]})
    case["control"].update(nstep=3)
    case["output"] = BASE["output"]
    return case


def npt_restart(root):
    case = periodic()
    run(case, root / "npt")
    with h5py.File(root / "npt" / TRAJECTORY) as f:
        assert json.loads(f.attrs["definition"])["model"]["topology"]["atoms"]
        assert np.any(f["cell"][-1] != f["force_cell"][-1])
        positions = f["position"][:]
        assert_allclose(
            f["reaction_coordinate_beads"][:],
            np.linalg.norm(positions[:, :, 3:6] - positions[:, :, :3], axis=-1),
            atol=1e-12,
        )
    # Translate a whole bead path by one saved lattice vector. Recovery must use
    # the saved cell for CV minimum images, even when switching to NVT.
    file = root / "npt" / CHECKPOINT
    with h5py.File(file, "r+") as cp:
        cell = cp["cell"][:].reshape(3, 3)
        x = cp["position"][:]
        expected = np.linalg.norm(x[:, 3:6] - x[:, :3], axis=-1)
        x[:, :3] += cell[:, 0]
        cp["position"][:] = x
    frozen = restart(case, file)
    frozen.pop("barostat")
    frozen["solver"]["integrator"] = "BCOCB"
    run(frozen, root / "frozen")
    with h5py.File(root / "frozen" / TRAJECTORY) as f:
        assert_allclose(f["reaction_coordinate_beads"][0], expected, rtol=1e-12)


def invalid(root):
    cases = [
        ("mode", {"ppi_estimator_mode": "off"}, "free_energy"),
        ("action", {"action": "ti"}, "trotter"),
        (
            "cyclic",
            {"placement": {"type": "cyclic_single_insertion_marginal", "bead_index": 0}},
            "bead_index",
        ),
        ("fixed", {"placement": dict(FIXED, bead_index=3)}, "bead_index"),
        ("cv", {"reaction_coordinate": {"type": "unknown"}}, "unknown CV"),
        ("bias", {"bias": {"type": "harmonic", "center": 1, "force_constant": -1}}, "force_constant"),
    ]
    for name, patch, error in cases:
        case = deepcopy(BASE)
        target = case["solver"] if name in ("mode", "action") else case["solver"]["umbrella"]
        target.update(patch)
        run(case, root / name, error=error)
    case = periodic()
    case["barostat"].update(type="flexible", constraint="Diag")
    run(case, root / "flex", error="flexible NPT")


def equal(left, right):
    for path in left.glob("*.h5"):
        with h5py.File(path) as a, h5py.File(right / path.name) as b:
            assert set(a) == set(b)
            for key in a:
                assert_array_equal(a[key][:], b[key][:], err_msg=key)


def parallel(root):
    for label, case in (("vacuum", deepcopy(BASE)), ("pressure", periodic())):
        case["control"]["ntraj"] = 5
        if label == "pressure":
            case["solver"]["umbrella"]["placement"] = FIXED
            case["solver"]["integrator"] = "GROMACS_vv"
        run(case, root / label)
        for mode in ("traj_para", "calc_para", "hybrid_para"):
            target = root / (label + mode)
            run(case, target, mode)
            equal(root / label, target)
        new = restart(case, root / label)
        run(new, root / (label + "serial"))
        run(new, root / (label + "parallel"), "calc_para")
        equal(root / (label + "serial"), root / (label + "parallel"))
    # A CV error on the leader after the worker gather must terminate all ranks.
    bad = deepcopy(BASE)
    bad["solver"]["umbrella"]["reaction_coordinate"]["geometry_epsilon"] = 100
    run(bad, root / "singular", "calc_para", error="bond")


def zero_bias(root):
    case = deepcopy(BASE)
    window = case["solver"].pop("umbrella")
    run(case, root / "bare")
    case["solver"]["umbrella"] = window
    window["bias"]["force_constant"] = 0
    run(case, root / "zero")
    with h5py.File(root / "bare" / TRAJECTORY) as a, h5py.File(root / "zero" / TRAJECTORY) as b:
        for key in a:
            assert_array_equal(a[key][:], b[key][:])
        assert_array_equal(b["umbrella_bias_energy"][:], 0)
    with h5py.File(root / "bare" / CHECKPOINT) as a, h5py.File(root / "zero" / CHECKPOINT) as b:
        assert_array_equal(a["rng_state"][:], b["rng_state"][:])


with tempfile.TemporaryDirectory() as directory:
    root = Path(directory)
    if len(ARGS) > 3:
        parallel(root)
    else:
        molecules(root)
        npt_restart(root)
        zero_bias(root)
        invalid(root)
