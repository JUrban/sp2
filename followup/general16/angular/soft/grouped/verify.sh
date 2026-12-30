#!/bin/bash
# Replay the twenty angular checks in a fresh temporary directory.
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=${1:-4}
kind=${2:-both}
test "$kind" = both || test "$kind" = first
if test "$#" -gt 2;then
    shift 2
    labels=("$@")
    all=0
else
    labels=(000 001 002 003 011 012 013 022 023 033 111 112 113 122 123 133 222 223 233 333)
    all=1
fi
tempdir=$(mktemp -d)
trap 'rm -rf "$tempdir"' EXIT
flags=(-O3 -march=native -std=c++20 -Wall -Wextra -fopenmp)
if test "${SANITIZE:-0}" = 1;then
    flags+=(-fsanitize=undefined -fno-sanitize-recover=all)
fi
"${CXX:-g++}" "${flags[@]}" cover.cpp -o "$tempdir/run"
for code in "${labels[@]}"; do
    python3 -ISB exact.py witness.json.xz "$code" --out "$tempdir/table"
    if test "$kind" = both; then
        python3 -ISB compare.py witness.json.xz "$code" "$tempdir/table"
    fi
    "$tempdir/run" 2 < "$tempdir/table"
done
if test "$all" = 1;then
    echo "All twenty checks passed for the piecewise constant bound 7244."
fi
