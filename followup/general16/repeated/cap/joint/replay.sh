#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -SB bounds.py | diff -u bounds.log -
python3 -SB boxes.py sixcap.json | diff -u boxes.log -
python3 -SB exchange.py | diff -u exchange.log -
python3 -B second.py | diff -u second.log -
cd ../../../defect/interpolate/full/even/quad/reverse
python3 -ISB exact.py | diff -u exact.log -
(
  cd pay
  python3 -ISB caps.py | diff -u caps.log -
  python3 -B prices.py | diff -u prices.log -
  python3 -B prices.py extended | diff -u cross.log -
)
(
  cd split
  python3 -ISB exact.py | diff -u exact.log -
  python3 -B tangent.py | diff -u tangent.log -
  python3 -B tangent.py extended | diff -u cross.log -
)
echo 'All seven-clique checks passed'
