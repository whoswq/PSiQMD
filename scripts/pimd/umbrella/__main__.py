"""Manage local psipimd umbrella windows from one experiment JSON."""

import argparse
import fcntl
import os
from pathlib import Path

from .analyze import analyze
from .config import load
from .prepare import prepare
from .run import run
from .status import status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare", "run", "status", "resume", "analyze"])
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--workspace", type=Path)
    parser.add_argument("--binary", type=Path)
    args = parser.parse_args()
    try:
        experiment = load(args.config, args.workspace, args.binary)
        if args.action == "status":
            if not all(status(experiment).values()):
                raise SystemExit(1)
            return
        experiment.workspace.mkdir(parents=True, exist_ok=True)
        descriptor = os.open(experiment.workspace, os.O_RDONLY | os.O_DIRECTORY)
        try:
            try:
                fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise RuntimeError("another umbrella operation owns the workspace") from None
            if args.action == "prepare":
                prepare(experiment)
            elif args.action == "analyze":
                analyze(experiment)
            else:
                run(experiment, resume=args.action == "resume")
        finally:
            os.close(descriptor)
    except (ValueError, KeyError, TypeError, OSError, RuntimeError) as error:
        parser.exit(1, f"umbrella: {error}\n")


if __name__ == "__main__":
    main()
