#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python -ISB sphere.py | diff -u sphere.log -
cd mixed
python -IB direct.py | diff -u direct.log -
python -IB credit.py | diff -u credit.log -
python -ISB interpolate.py | diff -u interpolate.log -
python -ISB tangent.py | diff -u tangent.log -
echo 'Spherical coefficients, signed inequalities and slopes agree.'
