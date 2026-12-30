#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OMP_NUM_THREADS=${1:-5}
flags=(-std=c++20 -fopenmp -O3)
if test "${SANITIZE:-0}" = 1; then
    flags+=(-fsanitize=undefined -fno-sanitize-recover=all)
fi
g++ "${flags[@]}" full.cpp -o "$work/check"
for h in 0 2 10; do
    python -IB build.py "$h.json" "$work/input" >/dev/null
    python -ISB audit.py "$h.json" "$work/input"
    "$work/check" < "$work/input"
done
