"""Compare a seeded FMO ensemble across serial and MPI trajectory partitions."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def run(command, work, output, expect_success=True):
    process = subprocess.run(
        [*command, "-p", "param.json", "-d", output], cwd=work,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=30,
    )
    if expect_success and process.returncode != 0:
        raise AssertionError(process.stdout)
    if not expect_success:
        assert process.returncode != 0 and "already exists" in process.stdout, process.stdout
    return work / output


def compare_table(left, right):
    a = left.read_text().splitlines()
    b = right.read_text().splitlines()
    assert len(a) == len(b) > 1 and a[0] == b[0], (left, right)
    for row_a, row_b in zip(a[1:], b[1:]):
        x, y = list(map(float, row_a.split())), list(map(float, row_b.split()))
        assert len(x) == len(y) > 0, (row_a, row_b)
        for u, v in zip(x, y):
            assert math.isfinite(u) and math.isclose(u, v, rel_tol=1e-8, abs_tol=1e-8), (left, u, v)


def fields(path):
    return dict(block.split("\n", 1) for block in path.read_text().strip().split("\n\n"))


def positions(directory, index):
    return fields(directory / f"record-dump{index}-0.ds")["integrator.x"]


def main():
    serial = [sys.argv[1]]
    sampler = [sys.argv[2]]
    separator = sys.argv.index("--", 5)
    launcher, postflags = sys.argv[5:separator], sys.argv[separator + 1:]
    mpi = [*launcher, sys.argv[3], *postflags]
    mpi_sampler = [*launcher, sys.argv[4], *postflags]
    fixture = Path(__file__).parent / "resume_mode/fmo/param_seed.json"
    param = json.loads(fixture.read_text())
    param["model"].update(Nb=2, N=14, tend="0.2 fs")
    param["solver"].update(M=3, sstep=1, dump_only_init=True)
    for mode in ("sum", "copy"):
        rule = param["record"][0]["rule"].replace("TWrho<", f"{mode}rho<", 1)
        param["record"].append({"mode": mode, "rule": rule, "save": f"{mode}.dat"})
    param["record"].append({"rule": "coherence<mij>:C(K0<mij>)", "save": "coherence.dat"})

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        config = work / "param.json"
        config.write_text(json.dumps(param))
        reference = run(serial, work, "serial")
        parallel = run(mpi, work, "mpi")
        assert json.loads((parallel / "input.json").read_text())["seed"] == param["seed"]
        initial_states = [positions(parallel, i) for i in range(3)]
        assert initial_states == [positions(reference, i) for i in range(3)]
        assert len(set(initial_states)) == 3, "repeated initial nuclear positions"
        for record in param["record"]:
            compare_table(reference / record["save"], parallel / record["save"])

        samples = run(sampler, work, "samples")
        parallel_samples = run(mpi_sampler, work, "mpi-samples")
        for i in range(3):
            sample = fields(samples / f"samp{i}.ds")
            assert sample == fields(parallel_samples / f"samp{i}.ds"), i
            assert sample["init.x"] == initial_states[i]
            assert all("nan" not in value.lower() and "inf" not in value.lower() for value in sample.values())

        run(mpi, work, "mpi", expect_success=False)
        param["BGIDX"] = 2
        param["solver"]["M"] = 1
        config.write_text(json.dumps(param))
        single = run(mpi, work, "idle-rank")
        assert positions(single, 2) == initial_states[2]
        reference_one = run(serial, work, "serial-one")
        compare_table(reference_one / "FMO_NAFTW1.dat", single / "FMO_NAFTW1.dat")

        del param["seed"]
        param["solver"]["M"] = 2
        config.write_text(json.dumps(param))
        generated = run(mpi, work, "generated-seed")
        param["seed"] = json.loads((generated / "input.json").read_text())["seed"]
        config.write_text(json.dumps(param))
        replay = run(serial, work, "replay")
        for index in (2, 3):
            assert positions(generated, index) == positions(replay, index)


if __name__ == "__main__":
    main()
