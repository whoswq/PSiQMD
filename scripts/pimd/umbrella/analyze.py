"""Run each configured estimator independently on production trajectories."""

import tempfile
from pathlib import Path

from .config import Experiment
from .prepare import write_input
from .status import status


def analyze(experiment: Experiment):
    if not all(status(experiment, verbose=False).values()):
        raise ValueError("incomplete windows, use status or resume before analysis")
    from ..free_energy import analysis, mbar, wham

    root = experiment.workspace / "analysis"
    if root.exists():
        root = Path(tempfile.mkdtemp(prefix="attempt-", dir=root))
    print("analysis directory", root, flush=True)
    for name in experiment.methods:
        directory = root / name
        path = directory.with_suffix(".json")
        write_input(path, {**experiment.analysis, "output": {"directory": str(directory)}})
        analysis.run_configured(mbar.prepare if name == "mbar" else wham.prepare, config=path)
