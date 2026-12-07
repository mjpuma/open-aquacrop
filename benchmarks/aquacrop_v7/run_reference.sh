#!/usr/bin/env bash
# Regenerate the AquaCrop v7 daily reference output used by benchmarks/fao_benchmark.py.
#
# Usage: benchmarks/aquacrop_v7/run_reference.sh [AQUACROP_SRC_DIR]
#
# Builds the official open-source AquaCrop (https://github.com/KUL-RSDA/AquaCrop,
# BSD-3, KU Leuven / FAO) with gfortran, checks that the build reproduces the
# reference output of its own test case, writes the benchmark projects
# (make_projects.py), runs them, and condenses the daily output into
# benchmarks/fao/reference/aquacrop_v7/ (extract_reference.py).
# The vendored reference was made from commit 0e653273fff32fdba01c4555a5f6e21adc707094
# (AquaCrop 7.4 development version, which reproduces the v7.3 test case bit for bit).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="${1:-$(mktemp -d)/AquaCrop}"
if [ ! -d "$SRC" ]; then
  git clone https://github.com/KUL-RSDA/AquaCrop "$SRC"
  git -C "$SRC" checkout 0e653273fff32fdba01c4555a5f6e21adc707094
fi
make -C "$SRC/src"
WORK="$(mktemp -d)"
cp -r "$SRC/testcase" "$WORK/check"
cp "$SRC/src/aquacrop" "$WORK/check/"
(cd "$WORK/check" && ./aquacrop >/dev/null)
for f in "$WORK"/check/OUTP_REF/*.OUT; do
  diff <(tail -n +2 "$f") <(tail -n +2 "$WORK/check/OUTP/$(basename "$f")") >/dev/null \
    || { echo "build does not reproduce $(basename "$f")"; exit 1; }
done
echo "AquaCrop build reproduces its reference test case."
python3 "$HERE/make_projects.py" "$WORK/bench"
cp "$SRC/src/aquacrop" "$WORK/bench/"
(cd "$WORK/bench" && ./aquacrop >/dev/null)
python3 "$HERE/extract_reference.py" "$WORK/bench/OUTP" "$HERE/../fao/reference/aquacrop_v7"
