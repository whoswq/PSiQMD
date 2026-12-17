"""Record real callback widths for a Cartesian well with an optional cell energy."""
import json
import os
from pathlib import Path

import numpy as np


def ForceField_parm(text):
    global periodic, batched, log
    params = json.loads(text)
    periodic = params["type"] == "NPTpyff"
    batched = params["batch_mode"] == "#batch"
    log = Path(params["log"]) / f"{os.getpid()}.txt"
    log.touch()


def ForceField_init(rdim, trajectory):
    x = np.arange(rdim, dtype=float) / 10 + trajectory
    initial = x, np.full_like(x, 42), np.full_like(x, 1836)
    return (*initial, 18.0) if periodic else initial


def _compute(energy, gradient, args, count):
    with log.open("a") as file:
        print(count, file=file)
    if periodic:
        virial, derivative, cell, *args = args
    position, flag, width = args
    assert position.shape == (width * count,) and not position.flags.writeable
    x = position.reshape(count, width)
    if (x[:, 0] == 123).any():
        raise ValueError("injected batch failure")
    energy[:] = 0.005 * (x*x).sum(axis=1)
    if flag:
        gradient[:] = 0.01 * position
    if periodic:
        h = cell.reshape(3, 3)
        energy[:] += 1e-5 * (h*h).sum()
        if flag:
            # U = .005 sum |r|^2 + 1e-5 ||h||^2. Vir already includes the cell term.
            r = x.reshape(count, -1, 3)
            virial.reshape(count, 3, 3)[:] = 0.01 * np.einsum("bni,bnj->bij", r, r) + 2e-5 * h @ h.T
            derivative.reshape(count, 3, 3)[:] = 2e-5 * h


def ForceField_npes(energy, gradient, hessian, *args):
    assert not batched
    _compute(energy, gradient, args, 1)


def ForceField_npes_batch(energy, gradient, hessian, *args):
    assert batched
    _compute(energy, gradient, args[:-2] if periodic else args[:-1], args[-1])
