"""Select the MB-pol gradient expansion while building a native AVX2 MBX."""
import argparse
import collections
import concurrent.futures
import heapq
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import tempfile

from retile_3b import dependencies, lower

WORKERS = re.compile(
    r"static void chunk(\d+)\(([^)]+)\) \{\n    #pragma omp simd simdlen\(4\)\n"
    r"    for \(int i = 0; i < 4; \+\+i\) \{\n(.*?)\n    \}\n\}\n", re.S)
OPERAND = re.compile(r"@(\d+)")
ARRAY = re.compile(r"([xtg])\[(\d+)\*(\d+) \+ i\]|e\[i\]")
VECTORS = """using Four = double __attribute__((vector_size(32)));
static inline Four load4(const double* p) {
    Four result;
    __builtin_memcpy(&result, p, sizeof(result));
    return result;
}
static inline void store4(double* p, Four v) { __builtin_memcpy(p, &v, sizeof(v)); }

"""


def recover(source):
    """Decode the shipped, fully functional scalar-lane source, without Git history."""
    workers = list(WORKERS.finditer(source))
    if [int(w[1]) for w in workers] != list(range(44)) or len({w[2] for w in workers}) != 1:
        raise ValueError("Unexpected MBX 1.4.3 trimer workers")
    for a, b in zip(workers, workers[1:]):
        if source[a.end():b.start()].strip():
            raise ValueError("Unrecognized code between workers")
    expected = [f"chunk{i}(x + lane, a, g + lane, e.data() + lane, t);" for i in range(44)]
    calls = [line.strip() for line in source[workers[-1].end():].splitlines() if "chunk" in line and "run_chunks" not in line]
    if calls != expected:
        raise ValueError("Unexpected trimer invocation order")
    graph = dependencies([w[3] for w in workers])
    outputs = sorted(lhs for lhs, _ in graph if lhs)
    if len(graph) != 26157 or outputs != sorted(["e[i]"] + [f"g[{i}*8 + i]" for i in range(36)]):
        raise ValueError("Incomplete trimer DAG")
    # Assign slots after consuming the last read, including read-modify-write.
    uses = collections.Counter(v for _, rhs in graph for v in OPERAND.findall(rhs))
    slots, free, statements = {}, list(range(1457)), []
    for i, (lhs, rhs) in enumerate(graph):
        def resolve(m):
            key = m[1]
            slot = slots[key]
            uses[key] -= 1
            if not uses[key]:
                heapq.heappush(free, slots.pop(key))
            return f"t[{slot}*8 + i]"

        rhs = OPERAND.sub(resolve, rhs)
        if not lhs:
            if not free:
                raise ValueError("Trimer scratch capacity exceeded")
            slot = slots[str(i)] = heapq.heappop(free)
            lhs = f"t[{slot}*8 + i]"
        statements.append((lhs, rhs))
    if slots:
        raise ValueError("Unexpected unused definitions")
    return graph, statements, workers[0][2]


def vector_line(line):
    # Preserve the RHS verbatim except for replacing array reads with unaligned loads.
    def address(m):
        if m[0] == "e[i]":
            return "e"
        if int(m[3]) != (4 if m[1] == "t" else 8):
            raise ValueError(m[0])
        return f"{m[1]} + {int(m[2]) * int(m[3])}"

    lhs, rhs = line.strip().split(" = ")
    rhs = ARRAY.sub(lambda m: f"load4({address(m)})", rhs)
    if "[i" in rhs or "+ i]" in rhs or not rhs.endswith(";"):
        raise ValueError(line)
    if lhs.startswith("const double "):
        return "    const auto " + lhs.split()[-1] + " = " + rhs
    return f"    store4({address(ARRAY.fullmatch(lhs))}, {rhs[:-1]});"


def expand(dag, block):
    graph, statements, signature = dag
    bodies = lower(statements, 4, block)
    if dependencies(bodies) != graph:
        raise ValueError("Trimer expressions or operands changed")
    lines = [VECTORS]
    calls = []
    for k, body in enumerate(bodies):
        lines.append(f"static void chunk{k}({signature}) {{")
        lines.extend(map(vector_line, body.splitlines()))
        lines.append("}\n")
        calls.append(f"    chunk{k}(x, a, g, e, t);")
    lines.append(f"static void run_chunks({signature}) {{")
    return "\n".join(lines + calls + ["}", ""])


def cache_bytes(cpu, kind, default):
    root = Path(f"/sys/devices/system/cpu/cpu{cpu}/cache")
    for folder in root.glob("index*"):
        try:
            if (folder / "level").read_text().strip() == "1" and (folder / "type").read_text().strip() == kind:
                size = (folder / "size").read_text().strip()
                if re.fullmatch(r"\d+K", size):
                    return int(size[:-1]) * 1024
        except OSError:
            continue
    return default


def blocks(icache):
    # Roughly 32 instruction bytes per assignment in this DAG on AVX2.
    # Probe quarter and full L1i workers, plus the original split.
    full = min(1024, max(512, icache // (32 * 64) * 64))
    return sorted({full // 4, 600, full})


def run(exe, outputs, *args):
    output = subprocess.check_output([exe, *map(str, args)], text=True)
    values = list(map(float, output.split()))
    if len(values) != (3 if args else outputs) or not all(map(math.isfinite, values)):
        raise ValueError(f"Invalid probe result from {exe}")
    return values


def choose(samples, calls=8):
    # T(n) = hot + startup/n, ns per SIMD tile for n consecutive calls.
    # Solve on groups 1 and 16. Hold back an independent timing at the dispatch size.
    costs = {}
    for block, rows in samples.items():
        cold, long_run, measured = map(statistics.median, zip(*rows))
        if min(cold, long_run, measured) <= 0:
            raise ValueError("Invalid timer result")
        hot = (16 * long_run - cold) / 15
        predicted = hot + (cold - hot) / calls
        costs[block] = (predicted, measured)
        print(f"block {block or 'original'}  predicted {predicted:.1f}  observed {measured:.1f} ns/call")
    best = min(costs, key=lambda b: costs[b][0])
    observed = min(costs, key=lambda b: costs[b][1])
    print(f"Predicted winner {best or 'original'}, measured winner {observed or 'original'}")
    if costs[best][1] > 1.01 * costs[observed][1]:
        best = observed
    # Avoid changing the executable on timer noise.
    return best if costs[best][1] < 0.98 * costs[0][1] else 0


def select(exes, dcache, outputs=5 * 8 * 37, calls=8):
    baseline = run(exes[0], outputs)
    samples = {0: []}
    for block, exe in exes.items():
        if not block:
            continue
        if all(abs(a-b) <= 2e-10 + 2e-11 * abs(a) for a, b in zip(baseline, run(exe, outputs))):
            samples[block] = []
        else:
            print(f"Rejecting block {block} on energy or gradient mismatch")
    order = list(samples)
    for _ in range(9):
        for b in order:
            samples[b].append(run(exes[b], outputs, dcache))
        order.append(order.pop(0))
    return choose(samples, calls)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--cpu", type=int)
    parser.add_argument("--block", type=int, help="Regenerate a specific shape without timing")
    args = parser.parse_args()
    if args.jobs < 1 or (args.block is not None and not 128 <= args.block <= 1024):
        parser.error("Use positive jobs and a block between 128 and 1024")
    here = Path(__file__).resolve().parent
    src = here.parents[1] / "src"
    source = src / "potential/3b/poly-3b-v2x.cpp"
    dest = source.with_name("psiqmd-trimer.inc")
    dag = recover(source.read_text())
    if args.block:
        dest.write_text(expand(dag, args.block))
        print(f"Explicit trimer expansion {args.block}")
        return

    allowed = os.sched_getaffinity(0)
    cpu = min(allowed) if args.cpu is None else args.cpu
    if cpu not in allowed:
        parser.error("Requested CPU is outside the current affinity mask")
    icache = cache_bytes(cpu, "Instruction", 32768)
    dcache = cache_bytes(cpu, "Data", 49152)
    print(f"CPU {cpu}, L1i {icache}, L1d {dcache} bytes", flush=True)
    shapes = [0] + blocks(icache)
    with tempfile.TemporaryDirectory() as folder:
        temp = Path(folder)
        flags = ["icpx", "-fopenmp", "-O3", "-std=c++17", "-march=x86-64-v3", "-I", src]
        probe = temp / "probe.o"
        subprocess.run([*flags, "-c", here / "probe_water.cpp", "-o", probe], check=True)

        def compile_probe(block):
            options = []
            if block:
                inc = temp / str(block) / "psiqmd-trimer.inc"
                inc.parent.mkdir()
                inc.write_text(expand(dag, block))
                options.extend(["-DPSIQMD_TRIMER_EXPANSION", "-I", inc.parent])
            exe = temp / f"test{block}"
            subprocess.run([*flags, *options, source, probe, "-o", exe], check=True)
            return exe

        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            exes = dict(zip(shapes, pool.map(compile_probe, shapes)))
        os.sched_setaffinity(0, {cpu})
        chosen = select(exes, dcache)
        print(f"Selected trimer expansion {chosen or 'original'}")
        if chosen:
            dest.write_text((temp / str(chosen) / "psiqmd-trimer.inc").read_text())
        else:
            dest.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
