#!/bin/sh
# From the repository root. Override the CPU via CORE if necessary.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
core=${CORE:-15}
dir=sprint/a53/four
tmp=$(mktemp "$dir/replay.XXXXXXXX")
trap 'rm "$tmp"' EXIT
for script in sprint/a17/check_cover13.py "$dir/cost.py" "$dir/list.py" "$dir/mixed.py" "$dir/double.py" "$dir/supplement.py" "$dir/primary.py"; do
    echo "$script"
    taskset -c "$core" venv/bin/python -B "$script"
done
for source in "$dir/star.cpp" sprint/a53/three/round.cpp; do
    echo "$source"
    taskset -c "$core" g++ -std=c++17 -O3 -ftrapv -Wall -Wextra "$source" -o "$tmp"
    taskset -c "$core" "$tmp"
done
