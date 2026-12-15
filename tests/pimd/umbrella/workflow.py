"""Nine NH3 windows from neighboring equilibrium restarts, including interrupted work."""
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import h5py
import numpy as np


CONFIG = "docs/modules/pimd/doc_guide/examples/umbrella/nh3.json"


def invoke(workspace, action, expected=0, config=CONFIG):
    command = [
        sys.executable,
        "-B",
        "-m",
        "scripts.pimd.umbrella",
        action,
        "--config",
        str(config),
        "--workspace",
        str(workspace),
        "--binary",
        sys.argv[1],
    ]
    process = subprocess.run(
        command, text=True, stderr=subprocess.STDOUT, stdout=subprocess.PIPE, timeout=120
    )
    assert process.returncode == expected, (command, process.stdout)
    return process.stdout


def check_profile(directory):
    for method in ("mbar", "wham"):
        root = directory / method
        metadata = json.loads((root / "summary.json").read_text())
        assert metadata["input"]["sample_count"] == 9 * 2 * (401 - 40)
        assert (root / "resampling_replicates.npz").is_file()
        profile = np.genfromtxt(root / "profile.csv", names=True, delimiter=",")
        inside = np.abs(profile["coordinate"]) < 0.85
        for key in ("primitive_pmf_hartree", "ppi_pmf_hartree", "ppi_standard_error_hartree"):
            assert np.isfinite(profile[key][inside]).all()
        assert np.loadtxt(root / "state_overlap.csv", delimiter=",").shape[0] == 9


def test(workspace):
    invoke(workspace, "prepare")
    stages = sorted(workspace.glob("window_*/*.json"))
    assert len(stages) == 18
    requests = [json.loads(path.read_text()) for path in stages]
    assert len({param["random"]["seed"] for param in requests}) == 18
    for i, request in enumerate(requests):
        assert request["solver"]["umbrella"]["window_id"] == i // 2
        if i == 0:
            assert "initialization" in request
            continue
        source = stages[i - 1 if i % 2 else i - 2].with_suffix("")
        assert request["restart"] == {"file": str(source), "restore_rng": False}
    lock = os.open(workspace, os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        assert "owns the workspace" in invoke(workspace, "resume", 1)
        assert "missing successful exit" in invoke(workspace, "status", 1)
    finally:
        os.close(lock)
    invoke(workspace, "run")
    assert "existing stage" in invoke(workspace, "run", 1)
    assert invoke(workspace, "status").count(" complete") == 18
    assert "running" not in invoke(workspace, "resume")
    invoke(workspace, "analyze")
    check_profile(workspace / "analysis")
    # A retry preserves both successful and partial analysis outputs.
    invoke(workspace, "analyze")
    check_profile(next((workspace / "analysis").glob("attempt-*")))

    def damage(index, field):
        with h5py.File(stages[index].with_suffix("") / "trajectory_000000.h5", "r+") as file:
            file[field][-1] += 1

    damage(1, "umbrella_bias_energy")
    damage(16, "time")
    assert invoke(workspace, "status", 1).count(" complete") == 15
    assert "incomplete windows" in invoke(workspace, "analyze", 1)
    assert invoke(workspace, "resume").count("running ") == 3
    assert invoke(workspace, "status").count(" complete") == 18
    archive = next(workspace.glob("previous-*"))
    assert not (workspace / "analysis").exists()
    check_profile(archive / "analysis")
    assert (archive / "window_0000/production/trajectory_000000.h5").is_file()
    assert not (archive / "window_0000/equilibration").exists()
    changed = json.loads(Path(CONFIG).read_text())
    changed["template"] = str(Path(CONFIG).resolve().parent / changed["template"])
    changed["centers"][0] = 0.75
    file = workspace / "changed.json"
    file.write_text(json.dumps(changed))
    assert "changed settings" in invoke(workspace, "resume", 1, file)


with tempfile.TemporaryDirectory() as directory:
    test(Path(directory))
