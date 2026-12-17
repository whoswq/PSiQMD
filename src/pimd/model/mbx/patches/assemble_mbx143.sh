#!/usr/bin/env bash
# Extract a fresh, independent source tree without changing the source repository.
set -euo pipefail
if [[ $# -ne 2 ]]; then
    echo "Usage: bash assemble_mbx143.sh MBX_GIT_REPO NEW_SOURCE_DIR" >&2
    exit 2
fi
patches=$(cd "$(dirname "$0")" && pwd)
repo=$(realpath "$1")
mkdir -- "$2"
cd "$2"
git -C "$repo" archive 6d6fe2c | tar -xf -
python3 -B "$patches/optimize_polynomials.py" .
patch -f -F0 --no-backup-if-mismatch -p1 < "$patches/mbx-1.4.3-modified.patch"
mkdir -p tools/psiqmd
cp "$patches"/{retile_3b.py,tune_3b.py,tune_pifs.py,probe_water.cpp} tools/psiqmd/
