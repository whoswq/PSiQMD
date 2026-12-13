#!/usr/bin/env python3
"""Generate the scalar DAG evaluator for the NH3 analytic PES.

The legacy source contains the potential, gradient, and Hessian as separately
expanded expressions.  This generator reads the potential expression, builds
its symbolic DAG, differentiates that DAG, and emits two scalar evaluators:

* energy: CSE over groups of 16 symmetry-adapted basis functions;
* gradient: term-major CSE followed immediately by a five-component update.

The checked-in include is used at build time.  Regeneration is a developer
operation and therefore does not add SymPy as a runtime or build dependency.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Iterable, Sequence

import sympy as sp


ENERGY_GROUP_SIZE = 16
ENERGY_VARIABLES = {
    "v",
    "v0",
    "v1",
    "v2",
    "v3",
    "v4",
    "v5",
    "v6",
    "s1",
    "s2",
    "s3",
    "s4",
    "s5",
}


def logical_statements(lines: Sequence[str]) -> list[str]:
    statements: list[str] = []
    buffer = ""
    for raw_line in lines:
        line = raw_line.split("!", 1)[0].strip()
        if not line:
            continue
        continued = line.endswith("&")
        if continued:
            line = line[:-1]
        if line.startswith("&"):
            line = line[1:]
        buffer += line
        if not continued:
            statements.append(buffer.strip())
            buffer = ""
    if buffer:
        raise ValueError("unterminated Fortran continuation")
    return statements


def normalize_for_sympy(expression: str) -> str:
    expression = re.sub(
        r"(?i)(\d+)\.(\d*)d0",
        lambda match: match.group(1)
        + (("." + match.group(2)) if match.group(2) else ""),
        expression,
    )
    return re.sub(r"(?i)(\d+)d0", r"\1", expression)


def parse_energy(source: str) -> tuple[sp.Expr, list[tuple[sp.Expr, sp.Expr]]]:
    lines = source.splitlines()
    start = next(
        index
        for index, line in enumerate(lines)
        if index > 300 and line.strip() == "! sinrho functions"
    )
    end = next(
        index
        for index, line in enumerate(lines)
        if index > start and line.strip().lower() == "if (flag > 0) then"
    )

    assignments: list[tuple[str, str]] = []
    for statement in logical_statements(lines[start + 1 : end]):
        if "=" not in statement or "==" in statement:
            continue
        left, right = statement.split("=", 1)
        assignments.append((left.strip().lower(), right.strip().lower()))

    # The fit is fixed. A zero parameter contributes neither energy nor derivatives.
    zeros = {
        name.lower(): sp.S.Zero
        for name in re.findall(r"(?im)^\s*real\(8\), parameter :: (\w+) = [+-]?0(?:\.0*)?d0\s*$", source)
    }
    coefficients: dict[sp.Symbol, sp.Expr] = {}
    for left, right in assignments:
        if left.startswith("fea"):
            coefficients[sp.Symbol(left)] = sp.sympify(normalize_for_sympy(right), locals=zeros)

    values: dict[sp.Symbol, sp.Expr] = {symbol: symbol for symbol in coefficients}
    for left, right in assignments:
        if left not in ENERGY_VARIABLES:
            continue
        values[sp.Symbol(left)] = sp.sympify(
            normalize_for_sympy(right),
            locals={**zeros, **{str(symbol): value for symbol, value in values.items()}},
        )

    energy = sp.expand(values[sp.Symbol("v")])
    terms = [
        (coefficient, sp.diff(energy, symbol))
        for symbol, coefficient in coefficients.items() if coefficient != 0
    ]
    return energy, terms


def declaration(names: Sequence[str]) -> list[str]:
    chunks = [names[index : index + 12] for index in range(0, len(names), 12)]
    result = ["      real(8) :: &"]
    for index, chunk in enumerate(chunks):
        suffix = ", &" if index + 1 < len(chunks) else ""
        result.append("         " + ", ".join(chunk) + suffix)
    return result


def assignment(target: str, expression: sp.Expr) -> list[str]:
    code = sp.fcode(
        expression,
        assign_to=target,
        source_format="free",
        standard=2003,
    )
    return ["      " + line for line in code.splitlines()]


def common_subexpressions(
    expressions: Sequence[sp.Expr],
    targets: Sequence[str],
    power_map: dict[sp.Expr, sp.Symbol],
) -> tuple[list[str], int]:
    replacements, reduced = sp.cse(
        [expression.xreplace(power_map) for expression in expressions],
        symbols=sp.numbered_symbols("t"),
        optimizations="basic",
        order="canonical",
    )
    result: list[str] = []
    for temporary, expression in replacements:
        result.extend(assignment(str(temporary), expression))
    for target, expression in zip(targets, reduced):
        result.extend(assignment(target, expression))
    return result, len(replacements)


def power_basis(
    variables: Iterable[sp.Symbol], maximum_power: int, coro: sp.Symbol
) -> tuple[dict[sp.Expr, sp.Symbol], list[str], list[str]]:
    power_map: dict[sp.Expr, sp.Symbol] = {}
    names: list[str] = []
    code: list[str] = []
    for variable in variables:
        for exponent in range(2, maximum_power + 1):
            symbol = sp.Symbol(f"{variable}p{exponent}")
            power_map[variable**exponent] = symbol
            names.append(str(symbol))
            previous = (
                f"{variable}*{variable}"
                if exponent == 2
                else f"{variable}p{exponent - 1}*{variable}"
            )
            code.append(f"      {symbol} = {previous}")
    for exponent in range(2, 9):
        symbol = sp.Symbol(f"cp{exponent}")
        power_map[coro**exponent] = symbol
        names.append(str(symbol))
        previous = "coro*coro" if exponent == 2 else f"cp{exponent - 1}*coro"
        code.append(f"      {symbol} = {previous}")
    return power_map, names, code


def subroutine_header(
    name: str, gradient: bool, power_names: Sequence[str], scratch_count: int
) -> list[str]:
    arguments = "v, dv, work" if gradient else "v, work"
    result = [
        f"   subroutine {name}({arguments})",
        "      implicit none",
        "      real(8), intent(out) :: v",
    ]
    if gradient:
        result.append("      real(8), intent(out) :: dv(6)")
    result.extend(
        [
            "      real(8), intent(in) :: work(6)",
            "      real(8) :: y1, y2, y3, y4, y5, coro",
            "      real(8) :: coefficient, coefficient_derivative, basis",
            "      real(8) :: basis_derivative(5)",
        ]
    )
    result.extend(
        declaration(list(power_names) + [f"t{index}" for index in range(scratch_count)])
    )
    result.extend(
        [
            "",
            "      y1 = work(1)",
            "      y2 = work(2)",
            "      y3 = work(3)",
            "      y4 = work(4)",
            "      y5 = work(5)",
            "      coro = work(6)",
            "",
        ]
    )
    return result


def generate_energy(
    energy: sp.Expr,
    terms: Sequence[tuple[sp.Expr, sp.Expr]],
    coordinates: Sequence[sp.Symbol],
    coro: sp.Symbol,
) -> list[str]:
    power_map, power_names, powers = power_basis(coordinates, 6, coro)
    zero_coefficients = {
        symbol: sp.S.Zero
        for symbol in energy.free_symbols
        if str(symbol).startswith("fea")
    }
    energy_offset = energy.xreplace(zero_coefficients)

    blocks: list[str] = []
    scratch_count = 0
    for first in range(0, len(terms), ENERGY_GROUP_SIZE):
        group = terms[first : first + ENERGY_GROUP_SIZE]
        expressions: list[sp.Expr] = []
        targets: list[str] = []
        for index, (coefficient, basis) in enumerate(group, 1):
            expressions.extend([coefficient, basis])
            targets.extend([f"coefficient_group({index})", f"basis_group({index})"])
        code, local_count = common_subexpressions(expressions, targets, power_map)
        scratch_count = max(scratch_count, local_count)
        blocks.extend(code)
        for index in range(1, len(group) + 1):
            blocks.append(
                f"      v = v + coefficient_group({index})*basis_group({index})"
            )
        blocks.append("")

    result = [
        "   subroutine nh3_pot_work_dag_energy(v, work)",
        "      implicit none",
        "      real(8), intent(out) :: v",
        "      real(8), intent(in) :: work(6)",
        "      real(8) :: y1, y2, y3, y4, y5, coro",
        f"      real(8) :: coefficient_group({ENERGY_GROUP_SIZE})",
        f"      real(8) :: basis_group({ENERGY_GROUP_SIZE})",
    ]
    result.extend(
        declaration(power_names + [f"t{index}" for index in range(scratch_count)])
    )
    result.extend(
        [
            "",
            "      y1 = work(1)",
            "      y2 = work(2)",
            "      y3 = work(3)",
            "      y4 = work(4)",
            "      y5 = work(5)",
            "      coro = work(6)",
            "",
        ]
    )
    result.extend(powers)
    result.append("")
    code, _ = common_subexpressions([energy_offset], ["v"], power_map)
    result.extend(code)
    result.append("")
    result.extend(blocks)
    result.append("   end subroutine nh3_pot_work_dag_energy")
    return result


def generate_gradient(
    energy: sp.Expr,
    terms: Sequence[tuple[sp.Expr, sp.Expr]],
    coordinates: Sequence[sp.Symbol],
    coro: sp.Symbol,
) -> list[str]:
    power_map, power_names, powers = power_basis([], 1, coro)
    zero_coefficients = {
        symbol: sp.S.Zero
        for symbol in energy.free_symbols
        if str(symbol).startswith("fea")
    }
    energy_offset = energy.xreplace(zero_coefficients)

    blocks: list[str] = []
    scratch_count = 0
    for coefficient, basis in terms:
        expressions = [
            coefficient,
            sp.diff(coefficient, coro),
            basis,
            *[sp.diff(basis, coordinate) for coordinate in coordinates],
        ]
        targets = [
            "coefficient",
            "coefficient_derivative",
            "basis",
            *[f"basis_derivative({index})" for index in range(1, 6)],
        ]
        code, local_count = common_subexpressions(expressions, targets, power_map)
        scratch_count = max(scratch_count, local_count)
        blocks.extend(code)
        blocks.extend(
            [
                "      v = v + coefficient*basis",
                "      dv(1:5) = dv(1:5) + coefficient*basis_derivative(1:5)",
                "      dv(6) = dv(6) + coefficient_derivative*basis",
                "",
            ]
        )

    result = subroutine_header(
        "nh3_pot_work_dag_gradient", True, power_names, scratch_count
    )
    result.extend(powers)
    result.append("")
    code, _ = common_subexpressions(
        [energy_offset, sp.diff(energy_offset, coro)], ["v", "dv(6)"], power_map
    )
    result.extend(code)
    result.extend(["      dv(1:5) = 0.0d0", ""])
    result.extend(blocks)
    result.append("   end subroutine nh3_pot_work_dag_gradient")
    return result


def generate(source: str) -> str:
    energy, terms = parse_energy(source)
    coordinates = sp.symbols("y1 y2 y3 y4 y5")
    coro = sp.Symbol("coro")
    result = [
        "! This file is generated by generate_pot_work_dag.py; do not edit.",
        "! The public NH3 potential interface remains in NH3-potential.f90.",
        "",
    ]
    result.extend(generate_energy(energy, terms, coordinates, coro))
    result.extend(["", ""])
    result.extend(generate_gradient(energy, terms, coordinates, coro))
    result.append("")
    return "\n".join(result)


def main() -> None:
    parser = argparse.ArgumentParser()
    script_directory = Path(__file__).resolve().parent
    parser.add_argument(
        "--source",
        type=Path,
        default=script_directory / "NH3-potential.f90",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=script_directory / "NH3-potential-dag.inc",
    )
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()

    generated = generate(arguments.source.read_text())
    if arguments.check:
        if not arguments.output.exists() or arguments.output.read_text() != generated:
            raise SystemExit(f"out of date: {arguments.output}")
        return
    arguments.output.write_text(generated)


if __name__ == "__main__":
    main()
