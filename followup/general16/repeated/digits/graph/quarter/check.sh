#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
for script in layers audit example ../triple/check
do
    python3 -ISB "$script.py" | diff -u "$script.log" -
    printf 'Passed %s\n' "$script"
done
bash ../finite/check.sh
echo 'All 87 comparisons passed.'
