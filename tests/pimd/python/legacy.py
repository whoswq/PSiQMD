"""Old momentum-bearing positional arguments must not shift the request flag."""

from callbacks import ForceField_init, ForceField_npes_batch, ForceField_parm


def ForceField_npes(V, dV, ddV, R, P, flag, rdim=3):
    raise AssertionError("unexpected legacy call")
