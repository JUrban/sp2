#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
python3 -ISB lower.py | diff -u lower.log -
echo 'Passed lower'
bash ../last/check.sh
echo 'All 95 comparisons passed.'
