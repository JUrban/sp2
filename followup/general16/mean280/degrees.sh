#!/bin/bash
# Check the degree certificates. Pass a CPU count, then optionally "sizes".
set -euo pipefail
cd "$(dirname "$0")"
jobs=${1:-4}
(
  cd link
  python -IB verify_rate.py | diff -u verify_rate.log -
  python -ISB second.py | diff -u second.log -
  python -IB verify_bands.py | diff -u check.log -
  python -ISB redo_bands.py | diff -u redo.log -
)
echo "All 29 two-projection checks passed twice"
bash marked/check.sh "$jobs" | diff -u marked/check.log -
echo "All three cyclic checks passed"
bash marked/audit.sh "$jobs" | diff -u marked/audit.log -
echo "Full degree audit passed"
if test "${2:-}" = sizes; then
  (cd ../angular/record && bash cover.sh 6999 "$jobs")
  (cd ../angular/soft/shell && bash verify.sh 2 "$jobs" && bash verify.sh 10 "$jobs")
fi
