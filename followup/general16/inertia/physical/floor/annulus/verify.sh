#!/usr/bin/env bash
# Theorem 1 uses only the first script.
set -euo pipefail
cd "$(dirname "$0")"
python -B angles.py | diff -u angles.log -
python -B data.py | diff -u data.log -
echo 'Chord checks passed.'
if [[ ${1:-} == --pair ]]
then
    bash ../verify.sh
fi
