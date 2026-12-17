"""Schedule the generated 1b–4b MBX 1.4.3 polynomial sources in a fresh PIFS checkout."""
import argparse
import re
from pathlib import Path

from retile_3b import render

TEMP = re.compile(r"\bt\d+\b")
DEF = re.compile(r"const double (t\d+)\s*=\s*([^;]+);")
SLOT = re.compile(r"t\[\d+\]")
WORKER = re.compile(r"void (fmgx?\d+)\(const double \*x, const double \*a, double \*t\) \{([^{}]+)\}")
WRITE = re.compile(r"(t\[\d+\]) =\s*([^;]+);")


def schedule(source, filename):
    """Compare live ranges for alternative depth-first traversals of immutable definitions."""
    nodes = list(DEF.finditer(source))
    first, end = nodes[0].start(), nodes[-1].end()
    definitions = {m[1]: m[0] for m in nodes}
    if len(nodes) != len(definitions) or DEF.sub("", source[first:end]).strip():
        raise ValueError("Expected a single straight-line block of unique temporaries")
    inputs = {m[1]: tuple(dict.fromkeys(TEMP.findall(m[2]))) for m in nodes}
    roots = tuple(dict.fromkeys(TEMP.findall(source[end:])))

    def pressure(order):
        live = set(roots)
        peak = total = len(live)
        for name in reversed(order):
            live.discard(name)
            live.update(inputs[name])
            peak = max(peak, len(live))
            total += len(live)
        if live or len(order) != len(nodes):
            raise ValueError("Missing, dead or out-of-order definitions")
        return peak, total

    def traverse(reverse):
        order = {}

        def emit(name):
            if name in order:
                return
            for child in (reversed(inputs[name]) if reverse else inputs[name]):
                emit(child)
            order[name] = None

        for root in roots:
            emit(root)
        return list(order)

    best = list(definitions)
    before = score = pressure(best)
    for order in (traverse(False), traverse(True)):
        peak, total = pressure(order)
        if peak <= score[0] and total < score[1]:
            best, score = order, (peak, total)
    # On AVX2 a smaller live set can still cost more spills. Break close ties
    # using the measured order for these two gradients, keeping the same DAG.
    preference = {"poly-3b-h2o-ion-v1x_deg4_filtered.cpp": False,
                  "poly_2b_A1B2Z2_C1D4_deg3_exp0_v1x.cpp": True}
    if filename in preference:
        best = traverse(preference[filename])
        score = pressure(best)
    if len(nodes) < 128 or filename == "poly_2b_A1B2Z2_C1_deg5_v1x.cpp":
        return source, before, before
    if before == score:
        return source, before, before
    indent = source[source.rfind("\n", 0, first) + 1:first]
    body = ("\n" + indent).join(definitions[t] for t in best)
    return source[:first] + body + source[end:], before, score


def methane(source):
    """Allocate stack slots only to values crossing worker boundaries. Reuse after last read."""
    workers = list(WORKER.finditer(source))
    calls = re.findall(r"(fmgx?\d+)\(x, a, t\);", source)
    if len(workers) not in (15, 73) or calls != [m[1] for m in workers]:
        raise ValueError("Unexpected methane worker order")
    prefix = source[:workers[0].start()]
    entry = source[workers[-1].end():]
    decl = re.search(r"double t\[(\d+)\];", entry)
    tail = entry[decl.end():]
    last = {}
    length = 0
    for worker in workers:
        if WRITE.sub("", worker[2]).strip():
            raise ValueError("Unsupported methane statement")
        for m in WRITE.finditer(worker[2]):
            if m[1] in last:
                raise ValueError("Repeated definition")
            for name in SLOT.findall(m[2]):
                if name not in last:
                    raise ValueError("Undefined methane operand")
                last[name] = length
            last[m[1]] = length
            length += 1
    for name in SLOT.findall(tail):
        last[name] = length
    if len(workers) == 15:
        # The energy pass streams intermediate values in near-numeric order.
        # Packing out holes preserves that locality better than a free list.
        ordered = sorted(last, key=lambda key: int(key[2:-1]))
        names = {key: f"t[{i}]" for i, key in enumerate(ordered)}
        result = SLOT.sub(lambda m: names[m[0]], source[:workers[-1].end()])
        result += entry[:decl.start()] + f"double t[{length}];" + SLOT.sub(lambda m: names[m[0]], tail)
        return result, int(decl[1]), length
    free, slots, count, index = [], {}, 0, 0

    def read(match):
        return slots[match[0]]

    def lower(worker):
        nonlocal index, count
        stop = index + len(WRITE.findall(worker[2]))

        def assignment(match):
            nonlocal index, count
            lhs, rhs = match.groups()
            value = SLOT.sub(read, rhs)
            for name in dict.fromkeys(SLOT.findall(rhs)):
                if last[name] == index and slots[name].startswith("t["):
                    free.append(slots[name])
            if last[lhs] < stop:
                slots[lhs] = "v" + lhs[2:-1]
                target = "const double " + slots[lhs]
            else:
                if not free:
                    free.append(f"t[{count}]")
                    count += 1
                target = slots[lhs] = free.pop()
            index += 1
            return f"{target} = {value};"

        return WRITE.sub(assignment, worker[0])

    body = WORKER.sub(lower, source[len(prefix):workers[-1].end()])
    if index != length or count >= int(decl[1]):
        raise ValueError("Invalid methane slot allocation")
    result = prefix + body + entry[:decl.start()] + f"double t[{count}];" + SLOT.sub(read, tail)
    return result, int(decl[1]), count


def methane_graph(source):
    """Compare expression operands by definition index even when storage is overwritten."""
    bindings, expressions = {}, []
    ref = re.compile(r"t\[\d+\]|\bv\d+\b")
    write = re.compile(r"(?:const double )?(t\[\d+\]|v\d+) =\s*([^;]+);")

    def resolve(match):
        return bindings[match[0]]

    for worker in WORKER.finditer(source):
        if write.sub("", worker[2]).strip():
            raise ValueError("Unrecognized generated methane statement")
        for m in write.finditer(worker[2]):
            expressions.append(ref.sub(resolve, m[2]))
            bindings[m[1]] = f"@{len(expressions)}"
    outputs = source[re.search(r"double t\[\d+\];", source).end():]
    return expressions, ref.sub(resolve, outputs)


def vectorize_nd(source):
    """Issue four independent dimers per AVX2 vector. Preserve nd as the external stride."""
    header = re.search(r"^std::vector<double> \w+::eval\(", source, re.M).start()
    start = source.index("    std::vector<double> energy(nd, 0.0);", header)
    loop = source.index("    for (size_t nv = 0; nv < nd; nv++) {", start)
    end = source.index("\n    }", loop)
    body = source[source.index("\n", loop)+1:end]
    gradient = "double* g" in source[header:start]
    g_param, g_arg = (", double* g", ", g") if gradient else ("", "")
    body = re.sub(r'^    ', '', body, flags=re.M)
    body = body.replace("const double t", "const auto t")
    body = re.sub(r"x\[(nv \+ nd \* \d+)\]", r"load(x + \1)", body)
    body = re.sub(r"(g|energy)\[([^\]]+)\]\s*=\s*([^;]+);", r"store(\1 + \2, \3);", body)
    if any(key in body for key in ("x[", "g[", "energy[")):
        raise ValueError("Unrecognized batch subscript")
    worker = f"""template<class Lane>
static void evaluate_lanes(size_t nv, size_t nd, const double* a, const double* x{g_param}, double* energy) {{
    // The public arrays need no vector alignment and keep the caller's full stride.
    auto load = [](const double* address) {{
        Lane value;
        std::memcpy(&value, address, sizeof(value));
        return value;
    }};
    auto store = [](double* address, Lane value) {{ std::memcpy(address, &value, sizeof(value)); }};
{body}
}}

"""
    entry = f"""    std::vector<double> energy(nd, 0.0);
    size_t nv = 0;
#if defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
    using Four = double __attribute__((vector_size(32)));
    for (; nd - nv >= 4; nv += 4)
        evaluate_lanes<Four>(nv, nd, a, x{g_arg}, energy.data());
#endif
    for (; nv < nd; ++nv)
        evaluate_lanes<double>(nv, nd, a, x{g_arg}, energy.data());"""
    return (source[:header].replace('#include "', '#include <cstring>\n#include "', 1)
            + worker + source[header:start] + entry + source[end+6:])


def transform(file):
    source = file.read_text()
    if file.name in ("poly-2b-v6x.cpp", "poly-3b-v2x.cpp"):
        width, block = (8, 400) if file.parent.name == "2b" else (4, 600)
        result = render(source, width, block)
        before, after = source.count("t["), result.count("t[")
    elif "A1B4_A1B4" in file.name:
        result, before, after = methane(source)
        if methane_graph(source) != methane_graph(result):
            raise ValueError("Methane operand or output changed")
    else:
        result, before, after = schedule(source, file.name)
        if "const size_t nd," in source:
            result = vectorize_nd(result)
    print(file.name, before, after, flush=True)
    if source != result:
        file.write_text(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    files = sorted((args.root / "src/potential").glob("[1-4]b/poly*.cpp"))
    if len(files) != 68:
        parser.error("Expected 68 MBX 1.4.3 polynomial compilation units, including NMA")
    for file in files:
        transform(file)
