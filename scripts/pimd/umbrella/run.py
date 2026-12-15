"""Schedule equilibrium and production jobs without modifying completed trajectories."""

from __future__ import annotations

from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import os
from pathlib import Path
import subprocess
import tempfile

from .config import Experiment, Stage
from .prepare import prepare
from .status import status, verify


def _execute(experiment: Experiment, stage: Stage):
    print("running", stage.directory, flush=True)
    command = [*experiment.command, "-p", str(stage.source), "-d", str(stage.directory)]
    log = stage.directory.with_suffix(".log")
    with log.open("w", encoding="utf-8") as output:
        result = subprocess.run(
            command,
            stdout=output,
            stderr=subprocess.STDOUT,
            env={**os.environ, "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"},
        )
    if result.returncode:
        raise RuntimeError(f"psipimd exited with {result.returncode}, see {log}")
    verify(stage)
    (stage.directory / "completed.json").write_text('{"exit_code": 0}\n', encoding="utf-8")


def _archive(experiment: Experiment, pending: list[Stage]):
    # Move all dependent results before replacing an upstream checkpoint. A second
    # interruption cannot make the old descendants look current on the next resume.
    archive = None
    for stage in reversed(pending):
        if not stage.directory.exists() and not stage.directory.with_suffix(".log").exists():
            continue
        if archive is None:
            archive = Path(tempfile.mkdtemp(dir=experiment.workspace, prefix="previous-"))
            print("preserving incomplete results in", archive)
        for old in (stage.directory, stage.directory.with_suffix(".log")):
            if old.exists():
                destination = archive / old.relative_to(experiment.workspace)
                destination.parent.mkdir(parents=True, exist_ok=True)
                old.rename(destination)
    analysis = experiment.workspace / "analysis"
    if archive is not None and analysis.exists():
        analysis.rename(archive / "analysis")


def run(experiment: Experiment, resume=False):
    existing = [
        s
        for s in experiment.stages
        if s.directory.exists() or s.directory.with_suffix(".log").exists()
    ]
    if existing and not resume:
        raise ValueError("existing stage outputs, use resume or select a new workspace")
    for stage in existing:
        if not stage.source.is_file() or not stage.directory.with_suffix(".log").is_file():
            raise ValueError(f"unrecognized existing results at {stage.directory}")
    prepare(experiment)
    complete = status(experiment, verbose=False)
    pending = [s for s in experiment.stages if not complete[s.directory]]
    if resume:
        _archive(experiment, pending)
    active = {}
    with ThreadPoolExecutor(max_workers=experiment.concurrency) as pool:
        while pending or active:
            for stage in pending.copy():
                if len(active) == experiment.concurrency:
                    break
                if stage.parent is None or complete[stage.parent]:
                    pending.remove(stage)
                    active[pool.submit(_execute, experiment, stage)] = stage
            if not active:
                raise RuntimeError("unresolved window dependencies")
            done, _ = wait(active, return_when=FIRST_COMPLETED)
            for task in done:
                task.result()
                complete[active.pop(task).directory] = True
