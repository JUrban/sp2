#!/usr/bin/env bash
# Proof checks. No fit or optimization files required.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")"
jobs=${1:-4}
kind=${2:-all}
if ! [[ "$jobs" =~ ^([1-9]|1[0-9]|20)$ ]]; then exit 1; fi
case "$kind" in all|angles|local|constants|radial) ;; *) exit 1;; esac
if test "$kind" = all || test "$kind" = angles; then
    for d in eighth twentieths fifth; do
        bash ../mean280/taper/total/check.sh "$d" "$jobs"
        bash ../mean280/taper/total/audit.sh "$d" "$jobs"
    done
fi
if test "$kind" = all || test "$kind" = constants; then
    python -B ../trace/check.py
    python -B ../varying/check.py
    python -B ../flat/check.py
    python -IB regression.py
fi
if test "$kind" = all || test "$kind" = local; then
    (
        cd ../../solo16/universal
        python -B verify.py --jobs "$jobs" ../../general16/tapered/claim.json
        python -B crosscheck.py --jobs "$jobs" ../../general16/tapered/claim.json
    )
fi
if test "$kind" = all || test "$kind" = radial; then
    python -IB check.py . | diff -u checkrad.log -
    python -IB cross.py .
    python -ISB surplus.py | diff -u surplus.log -
fi
echo "Passed $kind checks"
