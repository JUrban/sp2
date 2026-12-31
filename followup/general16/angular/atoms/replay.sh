#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
args=(contact.json short.json wide.json)
for file in "${args[@]}";do
    python3 -ISB integer.py "$file"
done | diff -u integer.log -
echo "ordinary recurrence OK"
python3 -B integral.py "${args[@]}" | diff -u integral.log -
echo "ordinary integral OK"
python3 -ISB fig.py "${args[@]}" | diff -u fig.log -
echo "counts OK"
bash planes/check.sh
