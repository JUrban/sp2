#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
for script in seed descent audit finish
do
    python3 -ISB "$script.py" | diff -u "$script.log" -
    printf 'Passed %s\n' "$script"
done
bash ../../../anchor/phase/circle/check.sh
bash ../quarter/check.sh
echo 'All 94 comparisons passed.'
