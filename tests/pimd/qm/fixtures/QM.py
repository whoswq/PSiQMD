"""Exercise the external process protocol with a separable harmonic potential."""
import argparse
import os
from pathlib import Path
import sys

parser = argparse.ArgumentParser()
for flag in ("-i", "-d", "-qm", "-t"):
    parser.add_argument(flag, required=True)
args = parser.parse_args()
assert args.qm == "mndo" and args.t == "0" and Path(args.i).is_file()
with Path("exec.log").open("a") as log:
    print("QM invocation", file=log)
path = Path(args.d) / "interface.ds"
assert not path.exists(), "stale result"
mode = os.getenv("TEST_QM_MODE", "harmonic")
if mode == "missing":
    sys.exit(0)
if mode == "fail":
    path.write_text("interface.eig psnd_real 1 99\n")
    sys.exit(17)
if mode == "payload":
    path.write_text(os.environ["TEST_QM_PAYLOAD"])
    sys.exit(0)

x = Path("init.xyz").read_text().splitlines()[2].split()
assert len(x) == 4 and x[0] == "H"
position = [float(s) / 0.529177210544 for s in x[1:]]
if os.getenv("TEST_QM_BAD_BEAD") in path.parts:
    sys.exit(19)
u = sum(v**2 for v in position) / 2
path.write_text("interface.stat psnd_int 1 0\n"
                f"interface.eig psnd_real 1 {u}\n"
                "interface.dE psnd_real 3\n" + " ".join(map(str, position)) +
                "\ninterface.nac psnd_real 3\n0 0 0\n")
