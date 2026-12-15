"""Native HDF5 to PMF. Exact two-state counts remove sampling error."""

import itertools
import json
from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from scripts.pimd.free_energy import analysis, mbar, wham
from scripts.pimd.free_energy.mbar_core import solve_mbar_from_counts
from scripts.pimd.free_energy.estimators import ppi_density
from scripts.pimd.free_energy.project import load_analysis_project
from scripts.pimd.free_energy.resources import ResourceLimits
from scripts.pimd.free_energy.samples import build_sample_store


def window(root, index, cyclic, periodic=False):
    directory = root / str(index)
    directory.mkdir()
    x = np.array(list(itertools.product([-0.5, 0.5], repeat=2)))
    # Uniform unbiased paths. A mismatched bead gets half the weight of a match.
    counts = [4, 3, 3, 2] if cyclic else [4, 4, 2, 2]
    if index:
        counts.reverse()
    x = np.tile(np.repeat(x, counts, axis=0), (8, 1))
    observables = x if cyclic else x[:, 0]
    center = index - 0.5
    force_constant = 2 * np.log(2.0)
    if periodic:
        observables = observables + np.pi
        observables[observables > np.pi] -= 2 * np.pi
        center += np.pi
    rows = len(x)
    placement = (
        {"type": "cyclic_single_insertion_marginal"}
        if cyclic
        else {"type": "single_bead_post_quantization", "bead_index": 0}
    )
    cv = (
        {"type": "dihedral", "atoms": [0, 1, 2, 3]}
        if periodic
        else {"type": "coordinate_component", "coordinate_index": 0}
    )
    umbrella = dict(
        window_id=index,
        coordinate_layout="cartesian_atoms" if periodic else "generalized_coordinates",
        reaction_coordinate=cv,
        bias=dict(type="harmonic", center=center, force_constant=force_constant),
        placement=placement,
    )
    parameter = dict(
        model=dict(type="md1d"),
        solver=dict(
            method="pimd",
            dt=0.1,
            nbead=2,
            ppi_estimator_mode="free_energy",
            action="trotter",
            umbrella=umbrella,
        ),
        control=dict(initial_sample=False, sample_interval=2, nstep=rows * 2, ntraj=2),
    )
    path = directory / "input.json"
    path.write_text(json.dumps(parameter))
    meta = dict(
        schema_version=2 if cyclic else 1,
        value_kind="angle" if periodic else "length",
        topology="periodic" if periodic else "linear",
        period=2 * np.pi if periodic else 0,
        cv_type_id=4 if periodic else 1,
        input=umbrella,
    )
    definition = dict(
        parameter,
        beta=1.0,
        thermostat=dict(temperature=1.0),
        system=dict(physical_mass=[1.0]),
        umbrella=meta,
        solver=dict(
            parameter["solver"],
            umbrella=dict(umbrella, reaction_coordinate=dict(cv, implementation_version=1)),
        ),
    )
    steps = np.arange(1, rows + 1, dtype=np.uint64) * 2
    for identifier in range(2):
        with h5py.File(directory / f"trajectory_{identifier:06d}.h5", "w") as file:
            file.attrs.update(
                format_version=5,
                kind="trajectory",
                physical_constants="CODATA 2022",
                units="atomic units: Cartesian bead positions (bohr), propagation momenta, positive gradients, energies (hartree), pressure (hartree/bohr^3)",
                trajectory_id=identifier,
                definition=json.dumps(definition),
                valid_sample_count=rows,
                last_sample_step=rows * 2,
            )
            file["sample_step"] = steps
            file["time"] = steps * 0.1
            file["potential_energy"] = np.full(rows, 0.125)
            file["force_contraction"] = np.full(rows, 0.5 / 192)
            suffix = "_beads" if cyclic else ""
            file["reaction_coordinate" + suffix] = observables
            file["ppi_cv_force_projection" + suffix] = -(x if cyclic else x[:, 0])
            component = np.log(2.0) * (x - (index - 0.5)) ** 2
            if cyclic:
                weights = np.exp(-component)
                bias = -np.log(weights.mean(axis=1))
                weights /= weights.sum(axis=1, keepdims=True)
                file["umbrella_component_mean_energy"] = (weights * component).sum(axis=1)
                file["umbrella_max_bead_weight"] = weights.max(axis=1)
                file["umbrella_weight_entropy"] = -(weights * np.log(weights)).sum(axis=1)
                file["umbrella_effective_bead_count"] = 1 / (weights**2).sum(axis=1)
            else:
                bias = component[:, 0]
            file["umbrella_bias_energy"] = bias
            file["biased_potential_energy"] = bias + 0.125
    return path


def config(root, cyclic, periodic=False):
    paths = [str(window(root, i, cyclic, periodic)) for i in range(2)]
    return dict(
        schema_version=1,
        input=dict(parameter_files=paths),
        profile=dict(
            bins=121,
            coordinate_range=[0, 2 * np.pi] if periodic else [-1.5125, 1.5125],
            report_range=[2.5, 3.8] if periodic else [-0.6, 0.6],
            bandwidth=0.2,
        ),
        uncertainty=dict(method="trajectory_jackknife", retain_profiles=True),
        output=dict(directory=str(root / "results")),
    )


class AnalysisTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.resources = ResourceLimits(1, 64, None, False)

    def project(self, data):
        path = self.root / "analysis.json"
        path.write_text(json.dumps(data))
        return load_analysis_project(path)

    def estimate(self, data, runner):
        data["output"]["directory"] = str(self.root / runner.__module__.split(".")[-1])
        project = self.project(data)
        summary = analysis.run_project(project, self.resources, runner)
        destination = project.output.directory
        frame_count = summary["input"]["sample_count"]
        self.assertLessEqual(summary["solver"]["target_effective_sample_size"], frame_count + 1e-9)
        overlap = np.loadtxt(destination / "state_overlap.csv", delimiter=",")
        np.testing.assert_allclose(overlap.sum(axis=1), 1.0, atol=1.0e-12)
        self.assertEqual(summary["uncertainty"]["replicates"], 2)
        return np.genfromtxt(destination / "profile.csv", delimiter=",", names=True)

    def exact_paths(self, cyclic):
        data = config(self.root, cyclic)
        mb = self.estimate(data, mbar.prepare)
        wh = self.estimate(data, wham.prepare)
        coordinate = mb["coordinate"]
        delta = coordinate[:, None] - np.array([-0.5, 0.5])
        kernel = np.exp(-0.5 * (delta / 0.2) ** 2)
        kernel[np.abs(delta) > 1.200001] = 0
        kernel /= np.sum(np.exp(-0.5 * (np.arange(-48, 49) / 8.0) ** 2)) * 0.025
        primitive = 0.5 * kernel.sum(axis=1)
        flux = 0.5 * ((-delta / 0.04) * kernel) @ np.array([0.5, -0.5])
        for profile in (mb, wh):
            np.testing.assert_allclose(
                profile["primitive_density"], primitive, rtol=0, atol=2.0e-12
            )
            np.testing.assert_allclose(
                profile["ppi_density"], primitive + flux / 48, rtol=0, atol=2.0e-12
            )
            np.testing.assert_allclose(
                profile["primitive_standard_error_hartree"], 0.0, atol=1.0e-12
            )

    def test_fixed(self):
        self.exact_paths(False)

    def test_cyclic(self):
        self.exact_paths(True)

    def test_periodic_bootstrap(self):
        data = config(self.root, True, True)
        data["uncertainty"] = dict(
            method="moving_block_bootstrap", replicates=2, block_length_frames=6
        )
        for runner in (mbar.prepare, wham.prepare):
            profile = self.estimate(data, runner)
            integral = profile["primitive_density"].sum() * 2 * np.pi / 121
            self.assertAlmostEqual(integral, 1.0, places=12)

    def test_classical_limit(self):
        x = np.array([0.2, 0.7, 0.1])
        coefficient, covariance, flux, result = ppi_density(3.0, 1, x, x, 0.4, x)
        self.assertEqual(coefficient, 0.0)
        np.testing.assert_array_equal(covariance, 0.0)
        np.testing.assert_array_equal(flux, 0.0)
        np.testing.assert_array_equal(result, x)

    def test_histogram_budget(self):
        data = config(self.root, False)
        data["profile"]["bins"] = 1_000_000
        with self.assertRaisesRegex(MemoryError, "grid exceeds"):
            analysis.run_project(self.project(data), self.resources, wham.prepare)

    def test_large_common_bias(self):
        solution = wham.solve_histogram_wham(
            np.array([[1, 2, 0]]), np.array([[1200.0, 1200.0, 0.0]])
        )
        np.testing.assert_allclose(
            solution.probability_mass, [1 / 3, 2 / 3, 0.0], atol=2.0e-13, rtol=0.0
        )

    def test_invalid_period(self):
        data = config(self.root, True, True)
        data["profile"]["coordinate_range"] = [0.0, 6.0]
        with self.assertRaisesRegex(ValueError, "period"):
            analysis.run_project(self.project(data), self.resources, wham.prepare)

    def test_reject_bad_data(self):
        data = config(self.root, True)
        data["input"].update(burn_frames=3, frame_stride=5)
        project = self.project(data)
        store = build_sample_store(project, self.resources, self.root)
        np.testing.assert_array_equal(store.step[:19], np.arange(8, 193, 10))
        del store
        path = self.root / "1" / "trajectory_000001.h5"
        with h5py.File(path, "r+") as file:
            original = file.attrs["definition"]
            definition = json.loads(original)
            definition["solver"]["umbrella"]["reaction_coordinate"]["coordinate_index"] = 1
            file.attrs["definition"] = json.dumps(definition)
        with self.assertRaisesRegex(ValueError, "incompatible window"):
            build_sample_store(project, self.resources, self.root)
        with h5py.File(path, "r+") as file:
            file.attrs["definition"] = original
            file["sample_step"][0] = 1
        with self.assertRaisesRegex(ValueError, "sample_step"):
            build_sample_store(project, self.resources, self.root)
        with h5py.File(path, "r+") as file:
            file["sample_step"][0] = 2
            file["umbrella_bias_energy"][0] = 123
        with self.assertRaisesRegex(ValueError, "umbrella_bias_energy"):
            build_sample_store(project, self.resources, self.root)
        with h5py.File(path, "r+") as file:
            file.attrs["valid_sample_count"] = 90
        with self.assertRaisesRegex(ValueError, "incomplete"):
            build_sample_store(project, self.resources, self.root)
        with h5py.File(path, "r+") as file:
            file.attrs["valid_sample_count"] = 96
            definition = json.loads(file.attrs["definition"])
            definition["system"]["physical_mass"] = [2.0]
            file.attrs["definition"] = json.dumps(definition)
        with self.assertRaisesRegex(ValueError, "incompatible model"):
            build_sample_store(project, self.resources, self.root)

    def test_no_overlap(self):
        with self.assertRaisesRegex(ValueError, "disconnected"):
            solve_mbar_from_counts(
                np.array([1, 1]),
                np.array([[0.0, 100.0], [100.0, 0.0]]),
                self.resources,
                self.root,
                tolerance=1.0e-11,
                max_evaluations=100,
                minimum_state_overlap=1.0e-6,
            )


if __name__ == "__main__":
    unittest.main()
