#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
for script in check ../verify ../colors
do
    python3 -ISB "$script.py" | diff -u "$script.log" -
    printf 'Passed %s\n' "$script"
done
for j in 3 4 5
do
    python3 -IB ../../plane.py "$j" --limit 0
done | diff -u ../../plane.log -
printf 'Passed plane\n'
bash ../../../rank/mixed/all/check.sh
echo 'All 83 comparisons passed.'
