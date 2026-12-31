#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
python -ISB test.py | diff -u test.log -
python -SB cross.py | diff -u cross.log -
python -SB adjusted.py | diff -u adjusted.log -
for name in adjusted/new*.json;do
   python -ISB ../../edge/barrier/test.py "$name" 3
   python -IB ../../edge/barrier/cross.py "$name" 3
done
echo "All adjusted checks passed"
