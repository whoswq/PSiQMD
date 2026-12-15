"""Reweight complete path configurations with MBAR and project onto equivalent beads."""

from . import analysis
from .mbar_core import build_reduced_bias_cache, solve_mbar
from .profile import ProfileHistogram


def prepare(store, project, resources, workspace):
    bias, diagnostics = build_reduced_bias_cache(store, resources, workspace)

    def solve(spec=None, initial_free=None):
        solution = solve_mbar(
            store,
            bias,
            resources,
            workspace,
            tolerance=project.solver.tolerance,
            max_evaluations=project.solver.max_evaluations,
            minimum_state_overlap=project.solver.minimum_state_overlap,
            multiplicity=spec.multiplicity if spec else None,
            initial_free=initial_free,
            label="replicate" if spec else "central",
        )
        histogram = ProfileHistogram(store, project.profile, resources)
        for rows in histogram.blocks():
            weights = solution.target_weights[rows, None] / store.observable_bead_count
            histogram.add(rows, histogram.indices(rows), weights)
        return solution, histogram.finish(project.quality)

    return (
        solve,
        diagnostics,
        {
            "estimator": "configuration_mbar",
            "unbiasing_equation": "configuration_level_unbinned_wham_mbar",
            "observable_projection": "uniform_observable_beads_per_configuration"
            if store.placement_id
            else "distinguished_bead",
            "state_free_energy_reference": "first_state_zero",
            "script_name": "scripts.pimd.free_energy.mbar",
        },
    )


if __name__ == "__main__":
    analysis.main(__doc__, prepare)
