"""A double-precision harmonic potential evaluated once per local bead batch."""

import json

import numpy as np
import torch


class Harmonic(torch.nn.Module):
    def __init__(self, stiffness):
        super().__init__()
        self.register_buffer("k", torch.tensor(stiffness, dtype=torch.float64))

    def forward(self, position):
        return 0.5 * self.k * position.square().sum(dim=1)


def ForceField_parm(parameters):
    global potential
    model = json.loads(parameters)
    device = torch.device(model["device"])
    if device.type == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA requested but unavailable")
    potential = Harmonic(model["stiffness"]).to(device).eval()


def ForceField_init(rdim, itraj):
    return np.arange(1, rdim + 1, dtype=float), np.zeros(rdim), np.ones(rdim)


def ForceField_npes(V, dV, ddV, R, flag, rdim):
    ForceField_npes_batch(V, dV, ddV, R, flag, rdim, 1)


def ForceField_npes_batch(V, dV, ddV, R, flag, rdim, batch_size):
    # One host-to-device copy for the entire local batch. Keep model weights resident.
    position = torch.tensor(R.reshape(batch_size, rdim), device=potential.k.device,
                            dtype=torch.float64, requires_grad=bool(flag))
    energy = potential(position)
    if flag:
        gradient, = torch.autograd.grad(energy.sum(), position)
        dV[:] = gradient.detach().cpu().numpy().ravel()
    V[:] = energy.detach().cpu().numpy()
