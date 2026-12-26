#!/bin/bash
# From the repository root.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v 1700000
cd sprint/a47
temporary=$(mktemp -d ./replay.XXXXXXXX)
trap 'rm -rf "$temporary"' EXIT
for test in checker eight; do
    taskset -c 9 g++ -O3 -std=c++17 "$test.cpp" -o "$temporary/$test"
    taskset -c 9 "$temporary/$test"
done
for test in capacity corner; do
    taskset -c 9 ../../venv/bin/python "$test.py"
done
