#!/usr/bin/env bash
# Build the original NAL 2D multigrid Navier-Stokes code (SRC-NAL-CODE) with a modern gfortran.
# The sources in src/ are byte-identical to the archive (conv/ and nsmg.zip, 2001); no edits are made.
# Output: <repo>/build/nal/nsmg  (gitignored)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../../.." && pwd)"
OUT="$REPO/build/nal"
mkdir -p "$OUT"
# Legacy-compatibility flags only (no numerics-altering options):
#   -std=legacy               accept F77 extensions used in the source
#   -ffixed-line-length-none  some lines exceed column 72
#   -fno-automatic            SGI/PowerFortran default: locals are SAVEd
#   -finit-local-zero         SGI default: uninitialised locals start at zero
FFLAGS="${FFLAGS:--O2 -std=legacy -ffixed-line-length-none -fno-automatic -finit-local-zero -w}"
cd "$HERE/src"
gfortran $FFLAGS cod1.f -o "$OUT/nsmg"
echo "built $OUT/nsmg"
