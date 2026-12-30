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
    for d in 2 10 40; do bash ../angular/soft/shell/verify.sh "$d" "$jobs" both; done
    bash ../angular/soft/grouped/verify.sh "$jobs" both
fi
if test "$kind" = all || test "$kind" = constants; then
    python -B ../trace/check.py
    python -B ../varying/check.py
    python -B ../flat/check.py
    dir=$(mktemp -d)
    trap 'rm -rf "$dir"' EXIT
    (cd ../diamond
     python -B table.py "$dir"/rebuild.json
     cmp "$dir"/rebuild.json table.json
     python -B check.py)
    python -IB regression.py
fi
if test "$kind" = all || test "$kind" = local; then
    (
        cd ../../solo16/universal
        python -B verify.py --jobs "$jobs" ../../general16/tier/claim.json
        python -B crosscheck.py --jobs "$jobs" ../../general16/tier/claim.json
    )
fi
if test "$kind" = all || test "$kind" = radial; then
    python -IB check.py . | diff -u checkrad.log -
    python -IB cross.py .
fi
echo "Passed $kind checks"
