"""Choose CSR loop unrolling or shared-column row pairs for each fixed PIFS fit."""
import argparse
import concurrent.futures
import os
from pathlib import Path
import re
import subprocess
import tempfile

from tune_3b import cache_bytes, select

HOLDERS = {2: "mbnrg_2b_A1B2Z2_A1B2Z2_deg4_v1", 3: "mbnrg_3b_A1B2_A1B2_A1B2_deg4_v2"}


def pair_rows(offset, column):
    """Greedily match long rows first, maximizing intersection over union."""
    n = len(offset) - 1
    if n <= 0 or offset[0] != 0 or offset[-1] != len(column):
        raise ValueError("Invalid matrix offsets")
    rows = []
    for begin, end in zip(offset, offset[1:]):
        cols = column[begin:end]
        if begin > end or cols != sorted(set(cols)) or any(c < 0 or c >= n for c in cols):
            raise ValueError("Expected sorted, unique CSR columns in each row")
        rows.append(set(cols))
    available = {i for i, row in enumerate(rows) if row}
    ids = [0] * n
    pairs = []
    for i in sorted(available, key=lambda i: (-len(rows[i]), i)):
        if i not in available:
            continue
        available.remove(i)
        if not available:
            break

        def overlap(j):
            common = len(rows[i] & rows[j])
            return common / (len(rows[i]) + len(rows[j]) - common)

        j = max(sorted(available), key=overlap)
        # Keep dissimilar rows on the original path to bound zero padding.
        if overlap(j) < 0.4:
            continue
        available.remove(j)
        first, second = sorted((i, j))
        pairs.append((first, second))
        ids[first], ids[second] = len(pairs), -len(pairs)
    return ids, pairs


def pair_header(source):
    def integers(name):
        m = re.search(rf"{name}\[\] = \{{([^}}]+)\}};", source)
        if not m:
            raise ValueError("Missing " + name)
        return [int(x) for x in m[1].replace(",", " ").split()]

    ids, pairs = pair_rows(integers("matrix_offset"), integers("matrix_index"))
    if not pairs:
        raise ValueError("No PIFS row pairs")
    # Emit only the schedule. C++ takes all weights directly from the fixed fit.
    return ("static constexpr int pair_id[] = {" + ", ".join(map(str, ids)) + "};\n"
            "static constexpr int pair_rows[][2] = {\n" +
            "".join(f"    {{{i}, {j}}},\n" for i, j in pairs) + "};\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--cpu", type=int)
    parser.add_argument("--unroll", default="auto", help="auto or two choices from 0,1,2,4,pair (2b then 3b)")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    src = here.parents[1] / "src"
    if args.jobs < 1:
        parser.error("Use a positive job count")
    if args.unroll == "auto":
        factors = None
    elif re.fullmatch(r"(?:[0124]|pair),(?:[0124]|pair)", args.unroll):
        factors = [int(v) if v.isdigit() else v for v in args.unroll.split(",")]
    else:
        parser.error("Use auto or two choices from 0,1,2,4,pair")

    for body, name in HOLDERS.items():
        if factors is None or factors[body-2] == "pair":
            folder = src / "potential" / f"{body}b"
            header = pair_header((folder / (name + ".cpp")).read_text())
            (folder / "psiqmd-pairs.inc").write_text(header)

    def options(body, variant):
        if variant == "pair":
            return ["-DPSIQMD_PIFS_PAIR", f"-Ipotential/{body}b"]
        return [f"-DPSIQMD_PIFS_UNROLL={variant}"] if variant else []

    if factors is None:
        allowed = os.sched_getaffinity(0)
        cpu = min(allowed) if args.cpu is None else args.cpu
        if cpu not in allowed:
            parser.error("Requested CPU is outside the current affinity mask")
        dcache = cache_bytes(cpu, "Data", 49152)
        print(f"PIFS on CPU {cpu}, L1d {dcache} bytes", flush=True)
        # Each standalone probe includes the actual holder so it sees the fit
        # tables and the same inline functions. Discard unrelated entry points.
        with tempfile.TemporaryDirectory() as folder:
            def compile_probe(shape):
                body, variant = shape
                exe = Path(folder) / f"pifs{body}-{variant}"
                subprocess.run(["icpx", "-fopenmp", "-O3", "-std=c++17", "-march=x86-64-v3", "-I", src,
                                "-ffunction-sections", "-Wl,--gc-sections", f"-DPSIQMD_PIFS_BODY={body}",
                                *options(body, variant), here / "probe_water.cpp", "-o", exe], cwd=src, check=True)
                return exe

            shapes = [(body, u) for body in HOLDERS for u in (0, 1, 2, 4, "pair")]
            with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
                probes = dict(zip(shapes, pool.map(compile_probe, shapes)))
            os.sched_setaffinity(0, {cpu})
            factors = []
            for body, sites, calls in ((2, 40, 1), (3, 36, 4)):
                print(f"PIFS {body}b")
                exes = {u: exe for (b, u), exe in probes.items() if b == body}
                factors.append(select(exes, dcache, 30 * (sites + 2), calls))

    print(f"Selected PIFS kernels {factors[0]},{factors[1]}")
    with (src / "Makefile").open("a") as makefile:
        for body, name in HOLDERS.items():
            flags = options(body, factors[body-2])
            if flags:
                print(f"potential/{body}b/libmbx_la-{name}.lo: CXXFLAGS += {' '.join(flags)}", file=makefile)


if __name__ == "__main__":
    main()
