#!/usr/bin/env python3
"""Generate the fused H5O2 PES value/gradient DAG evaluator.

The Tapenade reverse routine treats ``vec`` as a generic in/out array and
therefore saves and restores every overwritten slice.  In this PES the 7785
basis entries are actually static single assignments: every entry is written
once and depends only on invariant coordinates or earlier entries.  This
script parses that assignment graph, validates the SSA/topological contract,
and emits dedicated forward and reverse traversals without the conservative
array tape operations.  The generated kernel evaluates the basis, accumulates
the value in the canonical coefficient order, seeds the adjoints, and then
walks the same expression graph in reverse.  This avoids rebuilding all
primary and secondary invariants in a separate primal call.

The irreducible secondary sums and their adjoints share a permutation table
derived from the distinct-index loops in the primal routine. The remaining
coordinate chain uses Tapenade. The generated module is checked in, so
ordinary builds and force evaluations do not need Python.
"""

from __future__ import annotations

import argparse
import collections
import dataclasses
import itertools
import math
import re
from pathlib import Path
from typing import Iterable


ADJOINT_NAMES = {
    "vec": "vecb",
    "x": "xb",
    "y": "yb",
    "z": "zb",
    "u": "ub",
    "v": "vb",
    "w": "wb",
    "x2": "x2b",
    "x3": "x3b",
    "x4": "x4b",
    "x5": "x5b",
    "x6": "x6b",
    "x7": "x7b",
    "y2": "y2b",
    "y3": "y3b",
    "z2": "z2b",
    "ys": "ysb",
    "zs": "zsb",
    "us": "usb",
    "vs": "vsb",
    "ws": "wsb",
}


@dataclasses.dataclass(frozen=True)
class Reference:
    name: str
    first: int
    last: int
    is_section: bool

    @property
    def width(self) -> int:
        return self.last - self.first + 1

    def fortran(self) -> str:
        index = (
            f"{self.first}:{self.last}" if self.is_section else str(self.first)
        )
        return f"{self.name}({index})"

    def adjoint(self) -> str:
        try:
            name = ADJOINT_NAMES[self.name]
        except KeyError as error:
            raise ValueError(f"no adjoint mapping for {self.name}") from error
        index = (
            f"{self.first}:{self.last}" if self.is_section else str(self.first)
        )
        return f"{name}({index})"


@dataclasses.dataclass(frozen=True)
class Constant:
    value: str

    def fortran(self) -> str:
        return self.value


Factor = Reference | Constant


@dataclasses.dataclass(frozen=True)
class Assignment:
    target: Reference
    factors: tuple[Factor, ...]


REFERENCE_PATTERN = re.compile(
    r"^(?P<name>[a-z][a-z0-9]*)\((?P<first>\d+)(?::(?P<last>\d+))?\)$",
    re.IGNORECASE,
)


def parse_reference(text: str) -> Reference:
    match = REFERENCE_PATTERN.fullmatch(text.strip())
    if match is None:
        raise ValueError(f"unsupported Fortran reference: {text}")
    first = int(match.group("first"))
    last_text = match.group("last")
    return Reference(
        name=match.group("name").lower(),
        first=first,
        last=first if last_text is None else int(last_text),
        is_section=last_text is not None,
    )


def parse_factor(text: str) -> Factor:
    token = text.strip().lower()
    if re.fullmatch(r"\d+(?:\.\d*)?(?:d[+-]?\d+)?", token):
        return Constant(token)
    return parse_reference(token)


def extract_routine(source: str, name: str) -> str:
    lines = source.splitlines()
    start_pattern = re.compile(rf"^\s*SUBROUTINE\s+{re.escape(name)}\b", re.I)
    end_pattern = re.compile(
        rf"^\s*END\s+SUBROUTINE\s+{re.escape(name)}\s*$", re.I
    )
    starts = [index for index, line in enumerate(lines) if start_pattern.search(line)]
    if len(starts) != 1:
        raise ValueError(f"expected one {name} routine, found {len(starts)}")
    start = starts[0]
    end = next(
        (index for index in range(start + 1, len(lines)) if end_pattern.search(lines[index])),
        None,
    )
    if end is None:
        raise ValueError(f"unterminated routine {name}")
    return "\n".join(lines[start : end + 1])


def parse_parameters(source: str) -> tuple[int, int, int]:
    values: dict[str, int] = {}
    for name in ("ms", "mr", "ncoef"):
        match = re.search(
            rf"(?im)^\s*integer\s*,\s*parameter\s*::\s*{name}\s*=\s*(\d+)\s*$",
            source,
        )
        if match is None:
            raise ValueError(f"could not parse H5O2 parameter {name}")
        values[name] = int(match.group(1))
    if values["ncoef"] != values["ms"] + 3 * values["mr"]:
        raise ValueError("ncoef must equal ms + 3*mr")
    return values["ms"], values["mr"], values["ncoef"]


def parse_assignments(primal_routine: str, ms: int) -> list[Assignment]:
    marker = "! constant term"
    try:
        body = primal_routine[primal_routine.index(marker) :]
    except ValueError as error:
        raise ValueError("could not locate GETV_X5Y2 basis assignments") from error

    assignments: list[Assignment] = []
    for raw_line in body.splitlines():
        line = raw_line.split("!", 1)[0].strip()
        if not line.lower().startswith("vec(") or "=" not in line:
            continue
        left, right = (part.strip() for part in line.split("=", 1))
        target = parse_reference(left.lower())
        factors = tuple(parse_factor(part) for part in right.split("*"))
        assignment = Assignment(target=target, factors=factors)
        validate_assignment(assignment)
        assignments.append(assignment)

    definitions = [-1] * ms
    for order, assignment in enumerate(assignments):
        if assignment.target.name != "vec":
            raise ValueError("basis assignment target must be vec")
        if assignment.target.last >= ms:
            raise ValueError(f"basis target exceeds ms: {assignment.target.fortran()}")
        for index in range(assignment.target.first, assignment.target.last + 1):
            if definitions[index] != -1:
                raise ValueError(f"vec({index}) is assigned more than once")
            definitions[index] = order
        for factor in assignment.factors:
            if not isinstance(factor, Reference) or factor.name != "vec":
                continue
            if factor.last >= assignment.target.first:
                raise ValueError(
                    f"non-topological dependency {assignment.target.fortran()} <- "
                    f"{factor.fortran()}"
                )
            for index in range(factor.first, factor.last + 1):
                if definitions[index] == -1:
                    raise ValueError(f"vec({index}) is used before assignment")

    missing = [index for index, order in enumerate(definitions) if order == -1]
    if missing:
        raise ValueError(f"unassigned vec entries: {missing[:12]}")
    return assignments


def validate_assignment(assignment: Assignment) -> None:
    vector_widths = {
        factor.width
        for factor in assignment.factors
        if isinstance(factor, Reference) and factor.is_section
    }
    if vector_widths and vector_widths != {assignment.target.width}:
        raise ValueError(
            f"shape mismatch in {assignment.target.fortran()}: {vector_widths}"
        )
    if not assignment.target.is_section and vector_widths:
        raise ValueError(f"vector expression assigned to scalar {assignment.target.fortran()}")


def product(factors: Iterable[Factor]) -> str:
    rendered = [factor.fortran() for factor in factors]
    return "*".join(rendered) if rendered else "1.d0"


def reverse_assignment(assignment: Assignment) -> list[str]:
    seed = assignment.target.adjoint()
    lines: list[str] = []
    for factor_index, factor in enumerate(assignment.factors):
        if isinstance(factor, Constant):
            continue
        other_factors = (
            assignment.factors[:factor_index] + assignment.factors[factor_index + 1 :]
        )
        multiplier = product(other_factors)
        contribution = seed if multiplier == "1.d0" else f"{multiplier}*{seed}"
        if factor.is_section:
            lines.append(
                f"    {factor.adjoint()} = {factor.adjoint()} + {contribution}"
            )
        elif assignment.target.is_section:
            lines.append(
                f"    {factor.adjoint()} = {factor.adjoint()} + SUM({contribution})"
            )
        else:
            lines.append(
                f"    {factor.adjoint()} = {factor.adjoint()} + {contribution}"
            )
    lines.append(f"    {seed} = 0.d0")
    return lines


def replace_once(text: str, old: str, new: str, description: str) -> str:
    count = text.count(old)
    if count != 1:
        raise ValueError(f"expected one {description}, found {count}")
    return text.replace(old, new, 1)


def generated_dag_phase(assignments: list[Assignment]) -> str:
    primitive_names = sorted(
        {
            factor.name
            for assignment in assignments
            for factor in assignment.factors
            if isinstance(factor, Reference) and factor.name != "vec"
        }
    )
    missing_adjoint = [name for name in primitive_names if name not in ADJOINT_NAMES]
    if missing_adjoint:
        raise ValueError(f"missing primitive adjoints: {missing_adjoint}")

    lines = [
        "! Generated reverse-topological traversal of the static basis DAG.",
        "! The generated primal above supplies vec, so no vec tape is needed.",
    ]
    for name in primitive_names:
        lines.append(f"    {ADJOINT_NAMES[name]} = 0.d0")
    for assignment in reversed(assignments):
        lines.extend(reverse_assignment(assignment))
    return "\n".join(lines)


def generated_primal_and_seed_phase(assignments: list[Assignment]) -> str:
    lines = [
        "! Generated forward traversal of the static basis DAG.",
        "    vec = 0.d0",
    ]
    for assignment in assignments:
        lines.append(
            f"    {assignment.target.fortran()} = {product(assignment.factors)}"
        )
    lines.extend(
        [
            "! Preserve the canonical coefficient accumulation order.",
            "    value = 0.d0",
            "    DO coefficient_index=0,ms-1",
            "      value = value + coef(coefficient_index)*vec(coefficient_index)",
            "    END DO",
            "    vecb = coef(0:ms-1)*valueb",
            "    rvecb = 0.d0",
            "    DO tail_l=0,mr-1",
            "      DO tail_k=0,2",
            "        tail_value = rvec(tail_k+1)*vec(tail_l)",
            "        value = value + coef(ms+3*tail_l+tail_k)*tail_value",
            "        coefficient_seed = coef(ms+3*tail_l+tail_k)*valueb",
            "        rvecb(tail_k+1) = rvecb(tail_k+1) + &",
            "&         vec(tail_l)*coefficient_seed",
            "        vecb(tail_l) = vecb(tail_l) + &",
            "&         rvec(tail_k+1)*coefficient_seed",
            "      END DO",
            "    END DO",
            "! set C1 min as potential zero-point   ---- PES-4B",
            "    value = value + 153.012245695813d0",
        ]
    )
    return "\n".join(lines)


@dataclasses.dataclass(frozen=True)
class Secondary:
    target: Reference
    factors: tuple[str, ...]
    divisor: int


def secondary_groups(primal: str) -> dict[tuple[int, bool], list[Secondary]]:
    """Read the fixed-degree sums over distinct hydrogen and oxygen indices."""
    start = primal.index("! Irreducible secondaries")
    end = primal.index("! Reducible secondaries", start)
    body = re.sub(r"&\s*&", "", primal[start:end])
    groups = {}
    seen = collections.Counter()
    loops = []
    guards = []
    alias_scope = None
    for raw in body.splitlines():
        line = re.sub(r"\s", "", raw.split("!", 1)[0])
        if not line:
            continue
        if match := re.fullmatch(r"DO([ij])(\d)=(0,4|5,6)", line):
            family, index, bounds = match.groups()
            if bounds != {"i": "0,4", "j": "5,6"}[family] or int(index) != sum(
                var.startswith(family) for var in loops
            ):
                raise ValueError(f"unexpected permutation loop: {line}")
            loops.append(family + index)
            continue
        if line == "ENDDO":
            if alias_scope == loops:
                alias_scope = None
            loops.pop()
            continue
        if line == "ENDIF":
            guards.pop()
            continue
        if re.fullmatch(r"IF\([356]\.LE\.mdeg\)THEN", line):
            guards.append(None)
            continue
        # The i4 guard on ws(247) is a single-line IF.
        if match := re.fullmatch(r"IF\(([^)]+)\)(.+)", line):
            condition, line = match.groups()
            var = loops[-1]
            required = {f"{var}.NE.{v}" for v in loops[:-1] if v[0] == var[0]}
            if set(condition.split(".AND.")) != required:
                raise ValueError(f"unexpected permutation guard: {condition}")
            if line == "THEN":
                guards.append(var)
                continue
            inline_guard = var
        else:
            inline_guard = None
        if any(v[1] != "0" and v not in guards and v != inline_guard for v in loops):
            raise ValueError(f"missing distinct-index guard for {line}")
        if line == "di0j1=d(i0,j1)/120":
            alias_scope = loops.copy()
            continue
        if alias_scope == loops:
            line = line.replace("di0j1", "d(i0,j1)/120")
        match = re.fullmatch(r"([yzuvw]s\(\d+\))=\1\+(.+)/(\d+)", line)
        if not match:
            raise ValueError(f"unsupported secondary invariant: {line}")
        name, expression, divisor = match.groups()
        factors = tuple(expression.split("*"))
        for factor in factors:
            pair = re.fullmatch(r"d[2-5]?\((i[0-4]),([ij]\d)\)", factor)
            if not pair or not set(pair.groups()) <= set(loops) or pair[1] == pair[2]:
                raise ValueError(f"unexpected pair factor: {factor}")
        if int(divisor) == 0:
            raise ValueError(f"zero normalization for {name}")
        seen[name] += 1
        # Four distinct hydrogen indices already fix the fifth. One oxygen
        # fixes the other. The normalization is independent of this grouping.
        nh = sum(v.startswith("i") for v in loops)
        key = min(nh, 4), "j0" in loops
        term = Secondary(parse_reference(name), factors, int(divisor))
        groups.setdefault(key, []).append(term)

    expected = collections.Counter(
        f"{name}s({i})"
        for name, low, high in (("y", 0, 1), ("z", 0, 12), ("u", 1, 39),
                                ("v", 12, 113), ("w", 114, 338))
        for i in range(low, high)
    )
    # Preserve the fitted PES exactly: two sums feed ws(156), none feed ws(158).
    expected["ws(156)"] = 2
    del expected["ws(158)"]
    if loops or guards or seen != expected:
        raise ValueError("incomplete secondary invariant sums")
    return groups


def permutation_table() -> str:
    """A prefix of k hydrogens repeats (5-k)! times in lexicographic order."""
    columns = [
        ",".join(map(str, (*hydrogens, oxygen, 11 - oxygen)))
        for oxygen in (5, 6)
        for hydrogens in itertools.permutations(range(5))
    ]
    rows = [", ".join(columns[i : i + 4]) for i in range(0, len(columns), 4)]
    return (
        "    INTEGER, PARAMETER :: perm(7,240) = RESHAPE([ &\n      "
        + ", &\n      ".join(rows) + " ], [7,240])\n"
    )


def secondary_block(nh: int, oxygen: bool, terms: list[Secondary], reverse: bool) -> str:
    """Vectorize across permutations, leaving the shared pair updates serial."""
    stride = math.factorial(5 - nh)
    count = (240 if oxygen else 120) // stride
    # Four doubles per AVX2 vector. Keep the ten H-O pairs in one block.
    width = 4 if count % 4 == 0 else count
    factors = list(dict.fromkeys(f for term in terms for f in term.factors))
    shape = f"({width},{len(factors)})"
    names = "f, g" if reverse else "f"
    lines = [
        f"! {len(terms)} irreducible secondaries over {count} permutations.",
        "    BLOCK",
        "      INTEGER :: first, lane",
        f"      DOUBLE PRECISION :: f{shape}" + (f", g{shape}" if reverse else ""),
        f"!DIR$ ATTRIBUTES ALIGN:64 :: {names}",
        f"      DO first=1,{count*stride},{width*stride}",
    ]
    indices = [f"        DO lane=1,{width}"]
    for k, var in enumerate(("i0", "i1", "i2", "i3", "i4", "j0", "j1"), 1):
        if any(var in factor for factor in factors):
            indices.append(f"          {var} = perm({k},first+(lane-1)*{stride})")
    lines.extend(indices)
    for k, factor in enumerate(factors, 1):
        lines.append(f"          f(lane,{k}) = {factor}")
    lines.append("        END DO")
    if reverse:
        lines.append("        g = 0.d0")
    for term in terms:
        cols = [factors.index(f) + 1 for f in term.factors]
        operands = [f"f(:,{col})" for col in cols]
        if reverse:
            for i, col in enumerate(cols):
                rest = "*".join(operands[:i] + operands[i + 1 :]) or "1.d0"
                seed = f"({term.target.adjoint()}/{term.divisor}.d0)"
                lines.append(f"        g(:,{col}) = g(:,{col}) + {seed}*{rest}")
        else:
            lhs = term.target.fortran()
            value = f"SUM({'*'.join(operands)})/{term.divisor}.d0"
            lines.append(f"        {lhs} = {lhs} + {value}")
    if reverse:
        lines.extend(indices)
        for k, factor in enumerate(factors, 1):
            adjoint = factor.replace("(", "b(")
            lines.append(f"          {adjoint} = {adjoint} + g(lane,{k})")
        lines.append("        END DO")
    lines.extend(["      END DO", "    END BLOCK"])
    return "\n".join(lines) + "\n"


def generate_secondaries(primal: str, prefix: str, suffix: str) -> tuple[str, str]:
    groups = secondary_groups(primal)
    header = prefix[: prefix.index("! Test for compatibility, set mdeg")]
    header = re.sub(r"^    DOUBLE PRECISION :: tempb?\d*\n", "", header, flags=re.M)
    header = re.sub(r"^    EXTERNAL (?:PUSH|POP)CONTROL2B\n", "", header, flags=re.M)
    header = header.replace("mdeg, ", "").replace(", di0j1b", "").replace(", di0j1", "")
    forward = header + permutation_table() + (
        "    IF (m /= l7) ERROR STOP 'unexpected H5O2 basis size'\n"
    )
    start = prefix.index("! auxiliary distances")
    forward += prefix[start : prefix.index("! Irreducible secondaries")]
    end = suffix.index("    CALL POPCONTROL1B(branch)", suffix.index("    usb(0) = 0.d0"))
    reverse = suffix[:end]
    for name in ("db", "d2b", "d3b", "d4b", "d5b"):
        reverse += f"    {name} = 0.d0\n"
    for (nh, oxygen), terms in groups.items():
        forward += secondary_block(nh, oxygen, terms, False)
        reverse += secondary_block(nh, oxygen, terms, True)
    forward += prefix[prefix.index("! Reducible secondaries") :]
    reverse += suffix[suffix.index("    DO i=np3-1,0,-1") :]
    return forward, reverse


def generated_kernel(
    primal: str, reverse_routine: str, assignments: list[Assignment]
) -> str:
    phase_start_marker = "! Compute vec(0:*).  The code was created using these parameters:"
    suffix_marker = "    arg133(:) = us(1:38)*wsb(76:113)"
    phase_start = reverse_routine.find(phase_start_marker)
    suffix_start = reverse_routine.find(suffix_marker, phase_start)
    if phase_start < 0 or suffix_start < 0:
        raise ValueError("could not split Tapenade GETV_X5Y2_B around the vec phase")

    prefix = reverse_routine[:phase_start]
    suffix = reverse_routine[suffix_start:]
    prefix = replace_once(
        prefix,
        "SUBROUTINE GETV_X5Y2_B(m, d, db, vec, vecb)",
        "SUBROUTINE GETV_X5Y2_VALUE_B_DAG(m, d, db, vec, vecb, rvec, &\n"
        "&   rvecb, value, valueb)",
        "GETV_X5Y2_B header",
    )
    prefix = replace_once(
        prefix,
        "USE H5O2COEF, ONLY : nk",
        "USE H5O2COEF, ONLY : nk, ms, mr, coef",
        "GETV_X5Y2_B coefficient import",
    )
    prefix = replace_once(
        prefix,
        "    DOUBLE PRECISION :: db(0:nk-1, 0:nk-1), vecb(0:m-1)",
        "    DOUBLE PRECISION :: db(0:nk-1, 0:nk-1), vecb(0:m-1)\n"
        "    DOUBLE PRECISION :: rvec(0:3), rvecb(0:3), value, valueb\n"
        "    DOUBLE PRECISION :: coefficient_seed, tail_value\n"
        "    INTEGER :: coefficient_index, tail_k, tail_l",
        "GETV_X5Y2_B objective declarations",
    )
    suffix = replace_once(
        suffix,
        "END SUBROUTINE GETV_X5Y2_B",
        "END SUBROUTINE GETV_X5Y2_VALUE_B_DAG",
        "GETV_X5Y2_B end",
    )
    prefix, suffix = generate_secondaries(primal, prefix, suffix)
    generated_phase = "\n".join(
        [
            generated_primal_and_seed_phase(assignments),
            generated_dag_phase(assignments),
        ]
    )
    return prefix + generated_phase + "\n" + suffix


def generated_wrapper() -> str:
    return """SUBROUTINE GETVEC_VALUE_B_DAG(xn, xnb, value, valueb)
    USE H5O2COEF, ONLY : nk, ms
    IMPLICIT NONE
    DOUBLE PRECISION :: xn(0:2, 0:nk-1), xnb(0:2, 0:nk-1)
    DOUBLE PRECISION :: value, valueb
    DOUBLE PRECISION :: vec(0:ms-1), vecb(0:ms-1)
    DOUBLE PRECISION :: rvec(0:3), rvecb(0:3)
    DOUBLE PRECISION :: d0(0:nk-1, 0:nk-1), d0b(0:nk-1, 0:nk-1)
    DOUBLE PRECISION :: r0(0:nk-1, 0:nk-1), r0b(0:nk-1, 0:nk-1)

    CALL GETR0(xn, r0)
    CALL GETD0(r0, d0)
    CALL GETRVEC(4, r0, rvec)
    CALL GETV_X5Y2_VALUE_B_DAG(ms, d0, d0b, vec, vecb, rvec, rvecb, &
&     value, valueb)
    CALL GETRVEC_B(4, r0, r0b, rvec, rvecb)
    CALL GETD0_B(r0, r0b, d0, d0b)
    CALL GETR0_B(xn, xnb, r0, r0b)
    valueb = 0.d0
  END SUBROUTINE GETVEC_VALUE_B_DAG"""


def generated_entry_point() -> str:
    return """SUBROUTINE H5O2POT_VALUE_B(x, xb, value, valueb)
    IMPLICIT NONE
    DOUBLE PRECISION :: x(21), xb(21), value, valueb
    DOUBLE PRECISION :: xnuc(0:2, 0:6), xnucb(0:2, 0:6)
    INTEGER :: j

    DO j=1,3
      xnuc(j-1, 5) = x(j)
      xnuc(j-1, 6) = x(j+3)
      xnuc(j-1, 0) = x(j+6)
      xnuc(j-1, 1) = x(j+9)
      xnuc(j-1, 2) = x(j+12)
      xnuc(j-1, 3) = x(j+15)
      xnuc(j-1, 4) = x(j+18)
    END DO
    CALL GETVEC_VALUE_B_DAG(xnuc, xnucb, value, valueb)
    xb = 0.d0
    DO j=3,1,-1
      xb(j+18) = xb(j+18) + xnucb(j-1, 4)
      xb(j+15) = xb(j+15) + xnucb(j-1, 3)
      xb(j+12) = xb(j+12) + xnucb(j-1, 2)
      xb(j+9) = xb(j+9) + xnucb(j-1, 1)
      xb(j+6) = xb(j+6) + xnucb(j-1, 0)
      xb(j+3) = xb(j+3) + xnucb(j-1, 6)
      xb(j) = xb(j) + xnucb(j-1, 5)
    END DO
    valueb = 0.d0
  END SUBROUTINE H5O2POT_VALUE_B"""


def generate(kernel_source: str, coefficient_source: str) -> str:
    ms, mr, ncoef = parse_parameters(coefficient_source)
    primal = extract_routine(kernel_source, "GETV_X5Y2")
    reverse = extract_routine(kernel_source, "GETV_X5Y2_B")
    assignments = parse_assignments(primal, ms)
    scalar_edge_count = sum(
        assignment.target.width
        for assignment in assignments
        for factor in assignment.factors
        if isinstance(factor, Reference)
    )
    generated = "\n".join(
        [
            "! This file is generated by generate_value_gradient_dag.py; do not edit.",
            f"! Static basis DAG: {ms} scalar nodes in {len(assignments)} grouped assignments,",
            f"! {scalar_edge_count} scalar operand edges and {ncoef - ms} rvec-coupled terms.",
            "! The legacy Tapenade routines remain in h5o2pes_b_dv.f90 as the oracle.",
            "",
            "MODULE H5O2PES_VALUE_B_DAG",
            "  USE H5O2PES_B_DV",
            "  IMPLICIT NONE",
            "  PRIVATE",
            "  PUBLIC :: H5O2POT_VALUE_B",
            "CONTAINS",
            "",
            generated_entry_point(),
            "",
            generated_wrapper(),
            "",
            generated_kernel(primal, reverse, assignments),
            "",
            "END MODULE H5O2PES_VALUE_B_DAG",
            "",
        ]
    )
    return "\n".join(line.rstrip() for line in generated.splitlines()) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser()
    script_directory = Path(__file__).resolve().parent
    parser.add_argument(
        "--source", type=Path, default=script_directory / "h5o2pes_b_dv.f90"
    )
    parser.add_argument(
        "--coefficients", type=Path, default=script_directory / "h5o2coef.f90"
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=script_directory / "h5o2pes_value_b_dag.f90",
    )
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()

    generated = generate(
        arguments.source.read_text(), arguments.coefficients.read_text()
    )
    if arguments.check:
        if not arguments.output.exists() or arguments.output.read_text() != generated:
            raise SystemExit(f"out of date: {arguments.output}")
        return
    arguments.output.write_text(generated)


if __name__ == "__main__":
    main()
