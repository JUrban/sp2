#!/bin/bash
# Replay the second four-line law, including all projected caps.
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
jobs=${1:-4}
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || exit 2
if (( jobs > 20 )); then echo 'Use 1 through 20 workers.' >&2; exit 2; fi
work=$(mktemp -d "${TMPDIR:-/tmp}/d16-across.XXXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
table=${2:-fitted.json}
cxx=${CXX:-g++}
"$cxx" -std=c++20 -Wall -Wextra -O3 ../trig.cpp -o "$work/trig" -lgmpxx -lgmp
"$cxx" -std=c++20 -Wall -Wextra -O3 ../lower.cpp -o "$work/lower"
python3 -ISB -u realize.py "$table"
python3 -ISB -u cone.py "$table"
python3 -ISB -u ../testmarks.py 18 2 "$table"
python3 -ISB -u shared.py "$table"
python3 -ISB -u ../batch.py "$table" "$work/trig" "$work/compute" "$jobs" 999 2 999
python3 -ISB -u ../finish.py "$table" "$work/lower" "$work/compute" 999 2
echo 'PASS all-degree tests at 5000 after the new cuts'
