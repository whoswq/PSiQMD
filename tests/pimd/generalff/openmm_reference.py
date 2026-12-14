"""Generate the independent periodic NVE reference offline with OpenMM."""

import argparse
from pathlib import Path

import numpy as np
import openmm

from openmm_diagnostics import ALPHA, BOX, CUTOFF, TOL, reference


def generate(output):
    result = reference("periodic_chain5")
    with output.open("xb") as stream:
        np.savez_compressed(
            stream,
            positions_nm=result["position"],
            pe_kj=result["potential"],
            etot_kj=result["total"],
            mass_amu=result["mass"],
            dt_fs=0.25,
            nsteps=100,
            natom=len(result["mass"]),
            periodic=True,
            box_nm=BOX,
            cutoff_ang=10 * CUTOFF,
            alpha_per_ang=ALPHA / 10,
            ewald_tol=TOL,
            prmtop="periodic_chain5.prmtop",
            inpcrd="periodic_chain5.inpcrd",
            openmm_version=openmm.__version__,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new NPZ file for comparison with the archived data")
    generate(parser.parse_args().output)
