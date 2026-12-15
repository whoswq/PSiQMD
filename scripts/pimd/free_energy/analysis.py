"""Run either estimator on a validated project and its uncertainty replicates."""

from __future__ import annotations

import argparse
from dataclasses import replace
from pathlib import Path
import time
from typing import Callable

from .output import prepare_output, write_outputs
from .project import AnalysisProject, load_analysis_project
from .resampling import run_resampling
from .resources import ResourceLimits
from .samples import build_sample_store


def run_project(
    project: AnalysisProject, resources: ResourceLimits, prepare: Callable, *, overwrite=False
):
    prepare_output(project.output.directory, overwrite)
    started = time.perf_counter()
    with resources.cache_workspace("psiqmd-umbrella") as workspace:
        store = build_sample_store(project, resources, workspace)
        print(f"pooled {store.sample_count} paths from {len(store.states)} states", flush=True)
        solve, diagnostics, description = prepare(store, project, resources, workspace)

        def checked_solve(*args):
            solution, profile = solve(*args)
            minimum = project.quality.minimum_target_ess
            if solution.target_effective_sample_size < minimum:
                raise ValueError(
                    f"unbiased target ESS {solution.target_effective_sample_size:.8g} below {minimum:.8g}"
                )
            return solution, profile

        solution, profile = checked_solve()
        print(
            f"{description['estimator']} converged in {solution.evaluations} evaluations, "
            f"target ESS={solution.target_effective_sample_size:.8g}",
            flush=True,
        )
        arrays, metadata = run_resampling(
            store, solution, profile, project, resources, workspace, checked_solve
        )
        return write_outputs(
            project,
            resources,
            store,
            diagnostics,
            solution,
            profile,
            arrays,
            metadata,
            **description,
            wall_seconds=time.perf_counter() - started,
        )


def run_configured(
    prepare: Callable,
    *,
    config: Path,
    output: Path | None = None,
    threads: int | None = None,
    memory_mib: int | None = None,
    overwrite: bool = False,
) -> None:
    project = load_analysis_project(config)
    if output is not None:
        project = replace(project, output=replace(project.output, directory=output.resolve()))
    resources = ResourceLimits.from_mapping(
        project.resources_mapping,
        base_directory=project.path.parent,
        threads_override=threads,
        memory_mib_override=memory_mib,
    )
    run_project(project, resources, prepare, overwrite=overwrite)


def main(description: str, prepare: Callable) -> None:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument(
        "--output", type=Path, help="Output directory (overrides the project JSON)."
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=None,
        help="Override resources.threads from the analysis JSON.",
    )
    parser.add_argument(
        "--memory-mib",
        type=int,
        default=None,
        help="Override resources.memory_mib from the analysis JSON.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace known result files in output.directory.",
    )
    run_configured(prepare, **vars(parser.parse_args()))
