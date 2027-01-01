#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
for script in arithmetic long verify
do
    python3 -ISB "$script.py" | diff -u "$script.log" -
    printf 'Passed %s\n' "$script"
done
