"""Write inputs outside the fresh output directories required by psipimd."""

import json
from pathlib import Path

from .config import Experiment, read


def write_input(path: Path, data: dict):
    if path.exists():
        if read(path) != data:
            raise ValueError(f"changed settings for {path}, select a new workspace")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, allow_nan=False)
    with path.open("x", encoding="utf-8") as output:
        output.write(text + "\n")


def prepare(experiment: Experiment):
    for stage in experiment.stages:
        write_input(stage.source, stage.parameter)
