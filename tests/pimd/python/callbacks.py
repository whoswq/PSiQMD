"""Anisotropic oscillator with an optional cell term for callback protocol tests."""

import json

import numpy as np


def ForceField_parm(parameters):
    global config, initialized, calls
    assert "config" not in globals()
    config = json.loads(parameters)
    initialized = 0
    calls = 0
    return config.get("setup_status")


def ForceField_init(rdim, itraj):
    global initialized
    position = np.arange(rdim, dtype=float)[::-1] + initialized + 10 * itraj
    initialized += 1
    momentum = np.arange(2 * rdim, dtype=float)[::2]
    mass = np.ones(rdim)
    cell = 7
    if itraj == 4:
        mass[0] = 2
    if itraj == 5:
        cell = 8
    if itraj == 6:
        position = position[None, :]
    if itraj == 7:
        momentum[0] = np.nan
    if itraj == 8:
        mass[0] = -1
    if itraj == 9:
        return position, momentum
    values = (position[::-1], momentum, mass)
    return values + (cell,) if config["type"] == "NPTpyff" else values


def _compute(V, dV, ddV, R, flag, rdim, batch_size, Vir=None, dUdh=None, boxT=None):
    global calls
    assert not R.flags.writeable and ddV.size == 0
    for values in [V, dV, ddV, R]:
        assert values.flags.c_contiguous and values.ndim == 1 and values.dtype == np.float64
    assert V.size == batch_size and dV.size == R.size == batch_size * rdim
    if calls < 3 and config.get("batch_size") == 2:
        assert batch_size == [2, 2, 1][calls]
    calls += 1
    if R[0] == -100:
        raise TypeError("body sentinel")
    if R[0] == -101:
        V[0] = 9
        return
    if R[0] == -102:
        R[0] = 123
    if R[0] == -103:
        V.fill(np.inf)
        return
    if R[0] == -104:
        return 19
    x = R.reshape(batch_size, rdim)
    gradient = x * np.arange(1, rdim + 1) * config["scale"]
    V[:] = 0.5 * np.sum(x * gradient, axis=1)
    if flag:
        dV[:] = gradient.ravel()
    if boxT is not None:
        assert not boxT.flags.writeable and boxT.shape == (9,)
        h = boxT.reshape(3, 3)
        V[:] += 0.25 * np.sum(h**2)
        if flag:
            dUdh[:] = np.tile(0.5 * boxT, batch_size)
            Vir[:] = (gradient[:, :, None] * x[:, None, :] + 0.5 * (h @ h.T)).ravel()


def ForceField_npes(V, dV, ddV, *args):
    assert config["batch_mode"] == "#none"
    return _compute(V, dV, ddV, *args[-3:], 1, *args[:-3])


def ForceField_npes_batch(V, dV, ddV, *args):
    assert config["batch_mode"] == "#batch"
    if config["type"] == "NPTpyff":
        Vir, dUdh, boxT, R, flag, rdim, pressure, size = args
        assert pressure == 3
        return _compute(V, dV, ddV, R, flag, rdim, size, Vir, dUdh, boxT)
    else:
        return _compute(V, dV, ddV, *args)
