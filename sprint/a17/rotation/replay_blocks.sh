#!/bin/sh
# From the repository root, with NumPy installed in venv.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=sprint/a17/rotation
tmp=$(mktemp "$dir/check.XXXXXXXX")
trap 'rm -f "$tmp"' EXIT

for script in \
    sprint/a17/check_cover13.py \
    sprint/a17/check_line14.py \
    sprint/a17/three/check.py \
    sprint/lead/line/double.py \
    sprint/a53/four/cost.py \
    sprint/a53/four/list.py \
    sprint/a53/four/mixed.py \
    sprint/a53/four/double.py \
    sprint/a53/four/supplement.py \
    sprint/a53/four/primary.py \
    "$dir/check_mixed.py" \
    "$dir/check_block.py" \
    "$dir/orbit.py" \
    "$dir/multi/check.py" \
    sprint/lead/line/coupled/verify.py \
    "$dir/coupled/check_coupled.py"
do
    echo "$script"
    venv/bin/python -B "$script"
done
for source in sprint/a53/four/star.cpp sprint/a53/three/round.cpp
do
    echo "$source"
    g++ -std=c++17 -O3 -ftrapv -Wall -Wextra "$source" -o "$tmp"
    "$tmp"
done
echo 'Independent block checks passed'
