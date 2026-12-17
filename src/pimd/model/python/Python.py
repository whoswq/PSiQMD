"""Position-only callback bridge for the embedded Python force field."""

import importlib.util
import inspect
import json
from pathlib import Path
import sys
import tokenize

import numpy as np


def _callback(module, name, arity):
    function = getattr(module, name, None)
    if not callable(function):
        raise ValueError(f"{module.__file__} requires a callable {name}")
    try:
        signature = inspect.signature(function)
    except (TypeError, ValueError):
        # Some compiled callables do not expose a signature. Call them once as specified.
        return function
    positional = (inspect.Parameter.POSITIONAL_ONLY, inspect.Parameter.POSITIONAL_OR_KEYWORD)
    count = sum(p.kind in positional for p in signature.parameters.values())
    if count > arity:
        note = ", remove the momentum argument" if name.startswith("ForceField_npes") else ""
        raise ValueError(f"{name} expects {arity} positional arguments{note}")
    signature.bind(*([None] * arity))
    return function


def _check_status(name, status):
    if status is not None and status != 0:
        raise RuntimeError(f"{name} returned status {status}")


def _vector(value, size, name):
    array = np.asarray(value)
    if array.shape != (size,) or array.dtype.kind not in "iuf":
        raise ValueError(f"ForceField_init {name} must be a numeric vector of length {size}")
    # Own initialization data even when the module returns a view of reused scratch space.
    result = np.array(array, dtype=np.float64, order="C", copy=True)
    if not np.isfinite(result).all():
        raise ValueError(f"nonfinite ForceField_init {name}")
    return result


class ForceField:
    def __init__(self, parameters):
        settings = json.loads(parameters)
        self.ndof = settings["rdim"]
        self.dimension = settings["Ndim"]
        self.periodic = settings["type"] == "NPTpyff"
        self.batch = settings["batch_mode"] == "#batch"
        self.labels = []
        self.bonds = []
        self.workspace = {}
        self.hessian = np.empty(0)

        path = Path(settings["pymod_file"]).resolve(strict=True)
        with tokenize.open(path) as stream:
            self.source = stream.read()
        # Load exactly the selected file, even for two scripts with the same stem.
        spec = importlib.util.spec_from_file_location(f"_psipimd_force_{id(self)}", path)
        if spec is None:
            raise ValueError(f"pymod_file must name a Python source file, got {path}")
        self.module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = self.module
        sys.path.insert(0, str(path.parent))
        try:
            exec(compile(self.source, str(path), "exec"), vars(self.module))
            configure = _callback(self.module, "ForceField_parm", 1)
            self.initialize = _callback(self.module, "ForceField_init", 2)
            self.scalar = _callback(self.module, "ForceField_npes", 9 if self.periodic else 6)
            self.multiple = _callback(self.module, "ForceField_npes_batch", 11 if self.periodic else 7)
            _check_status("ForceField_parm", configure(parameters))
            self.position, self.masses, self.cell = self._initial(0)
        finally:
            sys.path.remove(str(path.parent))
            del sys.modules[spec.name]

    def _initial(self, trajectory):
        values = self.initialize(self.ndof, trajectory)
        count = 4 if self.periodic else 3
        if not isinstance(values, (tuple, list)) or len(values) != count:
            raise ValueError(f"ForceField_init must return {count} values")
        position = _vector(values[0], self.ndof, "R")
        _vector(values[1], self.ndof, "P")
        mass = _vector(values[2], self.ndof, "M")
        if (mass <= 0).any():
            raise ValueError("ForceField_init masses must be positive")
        cell = np.empty(0)
        if self.periodic:
            length = np.asarray(values[3])
            if length.ndim or length.dtype.kind not in "iuf" or not np.isfinite(length) or length <= 0:
                raise ValueError("ForceField_init requires a positive scalar box length")
            cell = (np.eye(self.dimension) * float(length)).ravel()
        return position, mass, cell

    def initial_positions(self, trajectory, beads):
        positions = np.empty((beads, self.ndof))
        for bead in range(beads):
            if trajectory == 0 and bead == 0:
                positions[bead] = self.position
                continue
            position, mass, cell = self._initial(trajectory)
            if not np.array_equal(self.masses, mass) or not np.array_equal(self.cell, cell):
                raise ValueError("ForceField_init must preserve the physical masses and reference cell")
            positions[bead] = position
        return positions.ravel()

    def ensemble_definition(self):
        return self.source

    def evaluate(self, position, cell, derivatives):
        count = position.size // self.ndof
        # Each partition has one full batch width and at most one shorter tail.
        if count not in self.workspace:
            if len(self.workspace) == 2:
                self.workspace.clear()
            tensor = count * cell.size
            self.workspace[count] = (np.empty(count), np.empty(position.size),
                                     np.empty(tensor), np.empty(tensor))
        output = self.workspace[count]
        for field in output:
            field.fill(np.nan)
        energy, gradient, virial, derivative = output
        args = [energy, gradient, self.hessian]
        if self.periodic:
            args.extend((virial, derivative, cell))
        args.extend((position, int(derivatives), self.ndof))
        if self.batch:
            if self.periodic:
                args.append(self.dimension)
            status = self.multiple(*args, count)
        else:
            status = self.scalar(*args)
        _check_status("ForceField_npes_batch" if self.batch else "ForceField_npes", status)
        return output
