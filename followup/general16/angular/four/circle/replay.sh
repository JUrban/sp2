#!/bin/bash
# Replay the entire theorem in infinite.pdf. Use an arbitrary empty scratch
# directory on local storage via TMPDIR. No Python packages are needed.
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
jobs=${1:-4}
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || exit 2
if (( jobs > 20 )); then echo 'Use 1 through 20 workers.' >&2; exit 2; fi
work=$(mktemp -d "${TMPDIR:-/tmp}/d16-four.XXXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
table=both2500.json
cxx=${CXX:-g++}
"$cxx" -std=c++20 -Wall -Wextra -O3 trig.cpp -o "$work/trig" -lgmpxx -lgmp
"$cxx" -std=c++20 -Wall -Wextra -O3 lower.cpp -o "$work/lower"
python3 -ISB -u testmarks.py 18 2 "$table"
python3 -ISB -u overlap.py "$table"
python3 -ISB -u capspan.py "$table"
python3 -ISB -u tangent.py "$table"
python3 -ISB -u batch.py "$table" "$work/trig" "$work/compute" "$jobs" 999 2 999
python3 -ISB -u finish.py "$table" "$work/lower" "$work/compute" 999 2
echo 'PASS all-degree tests for the 2500-line law'
