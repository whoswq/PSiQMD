"""Exercise psipimd startup in a fresh directory, directly or via CMake's MPI launcher."""

import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def run(work, *args, ranks=1, error=None, env=None):
    command = [str(Path(sys.argv[1]).resolve())]
    if len(sys.argv) > 2:
        separator = sys.argv.index("--", 4)
        command = [*sys.argv[2:4], str(ranks), *sys.argv[4:separator], *command, *sys.argv[separator + 1:]]
    result = subprocess.run(
        [*command, *args], cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, timeout=30, env=env,
    )
    output = result.stdout
    if error is None:
        assert result.returncode == 0, (result.args, output)
    else:
        assert result.returncode > 0 and error.lower() in output.lower(), (result.args, error, output)
        assert "Runtime initialization completed." not in output, output
    return output


def check_output(directory, data, mode, ranges, *, ntraj=1, nbead=1, batches=1,
                 verbose=False, timing=False, reused=False):
    snapshot = json.loads((directory / "input.json").read_text())
    # Direct Python equality would miss a change from true to 1 or 1.0.
    assert json.dumps(snapshot, sort_keys=True) == json.dumps(data, sort_keys=True), snapshot
    info = directory / "psipimd.INFO"
    if not reused:
        log_file, = directory.glob("*.log")
        assert re.fullmatch(r".+\.\d+\.log", log_file.name) and info.samefile(log_file)
        assert set(directory.iterdir()) == {directory / "input.json", info, log_file}
    log = info.read_text()
    assert "PSiQMD - Path Integral Molecular Dynamics" in log
    assert log.count("Runtime initialization completed.") == 1
    assert "Layout check only." in log
    groups = len(ranges)
    size = len(ranges[0])
    fields = {
        "Executable": "psipimd", "Parallel mode": mode, "MPI processes": size * groups,
        "Trajectory groups": groups, "Ranks per trajectory": size, "Number of trajectories": ntraj,
        "Number of beads": nbead, "Trajectory batches": batches,
    }
    for name, value in fields.items():
        assert re.search(rf"{name}\s+{value}\s*$", log, re.MULTILINE), (name, log)
    details = re.findall(
        r"World rank\s+(\d+)\s+group\s+(\d+)\s+bead rank\s+(\d+)\s+leader\s+(yes|no)"
        r"\s+beads\s+\[(\d+),\s*(\d+)\)", log,
    )
    expected = [
        (str(g * size + rank), str(g), str(rank), "no" if rank else "yes", str(start), str(end))
        for g, group in enumerate(ranges) for rank, (start, end) in enumerate(group)
    ]
    assert sorted(details) == (sorted(expected) if verbose else []), log
    assert ("World rank" in log) == verbose and ("Initialization time" in log) == timing, log
    if timing:
        assert re.search(r"Initialization time\s+[0-9.]+(?:[eE][+-]?\d+)?\s+s\b", log), log
    return log


def reject(work, text, error, *args, ranks=1):
    (work / "param.json").write_text(text)
    run(work, "-d", "invalid", *args, ranks=ranks, error=error)
    assert not (work / "invalid").exists(), (text, args)


def serial(work):
    version = run(work, "--version")
    help_text = run(work, "--help")
    for flag in ("p", "d", "w", "verbose", "timing", "para_flag"):
        assert f"-{flag} (" in help_text, help_text
    run(work, error="param.json")
    assert not list(work.iterdir())

    config = work / "param.json"
    config.write_text("{}")
    run(work)
    directory = work / "default"
    log = check_output(directory, {}, "no_para", [[(0, 1)]])
    revision = re.search(r"Version\s+(\S+)", log)
    assert revision and revision.group(1) in version, (version, log)

    data = {
        "model": "future", "model_parm": {"mass": 1.0}, "solver": "unregistered",
        "solver_parm": {"ntraj": 3, "nbead": 8, "extra": [True, 0, None, {"a": 0.123456789012345}]},
        "unknown": {"nested": ['a / b, "c+"', False, 1, 2.0, 18446744073709551617]},
    }
    raw = json.dumps(data, indent=2).replace("2.0", "2e0").replace("\n", "\r\n")
    config.write_bytes((raw + "\r\n").encode())
    (directory / "keep").write_text("keep")
    external = work / "psipimd.INFO"
    external.write_text("preserve")
    before = {path: path.read_bytes() for path in directory.iterdir()}
    run(work, error="default")
    assert {path: path.read_bytes() for path in directory.iterdir()} == before
    run(work, "-p", config, "-d", directory, "-w", "-para_flag=no_para", "-verbose", "-timing",
        env=dict(os.environ, GLOG_log_link=str(work), GLOG_minloglevel="2"))
    assert not external.is_symlink() and external.read_text() == "preserve"
    assert config.read_bytes() == (directory / "input.json").read_bytes()
    check_output(directory, data, "no_para", [[(0, 8)]], ntraj=3, nbead=8, batches=3,
                 verbose=True, timing=True, reused=True)
    assert (directory / "keep").read_text() == "keep"

    for text in ("", "{", "{} {}", "[]", '{"a":1,}', '{"x"}', '{"a":[1,]}', '{} /*', '{"n":+1}',
                 '{"a":01}', '{"x":1e+}', '{"a":"incomplete'):
        reject(work, text, "param.json")
    reject(work, '{"solver_parm":{},"control":{"ntraj":3}}', "cannot combine")
    reject(work, '{"solver_parm":{},"solver":{"nbead":1}}', "cannot combine")
    reject(work, '{"solver_parm":{},"parallel":{"ranks_per_trajectory":1}}', "cannot combine")
    reject(work, '{"solver_parm":{"ntraj":1,"ntraj":2}}', "duplicate input key ntraj")
    reject(work, '{"extra":[{"x":1,"x":2}]}', "duplicate input key x")
    reject(work, '{"extra":1e400}', "number overflow")
    reject(work, '{"control":{"ntraj":false}}', "control.ntraj")
    reject(work, '{"solver":{"nbead":4,"ppi_estimator_mode":"full"}}', "control.ntraj")
    reject(work, '{"solver":{"nbead":2e0}}', "solver.nbead")
    reject(work, '{"parallel":{"ranks_per_trajectory":0}}', "parallel.ranks_per_trajectory")
    reject(work, '{"solver_parm":{"nbead":18446744073709551617}}', "nbead")
    reject(work, '{"solver_parm":{"ntraj":1e0}}', "ntraj")
    reject(work, '{"solver_parm":[]}', "solver_parm")
    for key in ("ntraj", "nbead", "ranks_per_trajectory"):
        mode = "hybrid_para" if key == "ranks_per_trajectory" else "no_para"
        for value in (0, -1, True, 1.5, "1", 2147483648):
            reject(work, json.dumps({"solver_parm": {key: value}}), key, "-para_flag=" + mode)
    reject(work, "{}", "unknown", "-para_flag=unknown")
    reject(work, "{}", "unknown", "-para_flag=")
    reject(work, "{}", "ranks_per_trajectory", "-para_flag=hybrid_para")
    reject(work, '{"solver_parm":{"ranks_per_trajectory":1}}', "ranks_per_trajectory")
    for option in ("s", "r", "read_seed"):
        reject(work, "{}", "unknown", "-" + option + "=1")


def parallel(work):
    config = work / "param.json"
    config.write_text("{}")
    run(work, "-verbose", ranks=4)
    check_output(work / "default", {}, "calc_para", [[(0, 1), (1, 1), (1, 1), (1, 1)]], verbose=True)
    for mode, ntraj, per_group, batches in (
        ("calc_para", 2, [(0, 3), (3, 5), (5, 7)], 2),
        ("traj_para", 10, [(0, 7)], 3),
        ("hybrid_para", 3, [(0, 4), (4, 7)], 2),
    ):
        data = {"solver_parm": {"ntraj": ntraj, "nbead": 7}}
        if mode == "hybrid_para":
            data["solver_parm"]["ranks_per_trajectory"] = 2
        config.write_text(json.dumps(data))
        ranks = 3 if mode == "calc_para" else 4
        run(work, "-para_flag=" + mode, "-d", mode, "-verbose", "-timing", ranks=ranks)
        check_output(work / mode, data, mode, [per_group] * (ranks // len(per_group)),
                     ntraj=ntraj, nbead=7, batches=batches, verbose=True, timing=True)

    structured = {
        "control": {"ntraj": 3}, "solver": {"nbead": 7, "dt": 1.5e-14},
        "parallel": {"ranks_per_trajectory": 2}, "random": {"seed": 18446744073709551615},
    }
    config.write_text(json.dumps(structured))
    run(work, "-para_flag=hybrid_para", "-d", "structured", "-verbose", ranks=4)
    check_output(work / "structured", structured, "hybrid_para", [[(0, 4), (4, 7)]] * 2,
                 ntraj=3, nbead=7, batches=2, verbose=True)
    assert config.read_bytes() == (work / "structured" / "input.json").read_bytes()

    reject(work, "{}", "no_para", "-para_flag=no_para", ranks=2)
    reject(work, "{}", "ntraj", "-para_flag=traj_para", ranks=2)
    reject(work, '{"solver_parm":{"ranks_per_trajectory":3}}', "ranks_per_trajectory must divide the MPI process count",
           "-para_flag=hybrid_para", ranks=4)
    reject(work, '{"parallel":{"ranks_per_trajectory":2}}', "ntraj must be at least the trajectory group count (2)",
           "-para_flag=hybrid_para", ranks=4)
    reject(work, "{", "param.json", ranks=2)
    reject(work, '{"control":{},"control":{"ntraj":2}}', "duplicate input key control", ranks=4)

    config.write_text("{}")
    occupied = work / "occupied"
    occupied.write_text("keep")
    run(work, "-w", "-d", occupied, ranks=2, error="occupied")
    assert occupied.read_text() == "keep"
    for blocked in ("input.json", "psipimd.INFO"):
        output = work / ("blocked-" + blocked)
        (output / blocked).mkdir(parents=True)
        run(work, "-w", "-d", output, ranks=2, error=blocked)
        assert (output / blocked).is_dir()
        for log in output.glob("*.log"):
            assert "Runtime initialization completed." not in log.read_text()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        if len(sys.argv) == 2:
            serial(Path(tmp))
        else:
            parallel(Path(tmp))
