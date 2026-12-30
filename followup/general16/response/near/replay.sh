#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")"
jobs=${1:-4}
[[ "$jobs" =~ ^([1-9]|1[0-9]|20)$ ]] || exit 1
export LC_ALL=C
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
sha256sum -c SHA256SUMS
export D16_WINDOW=$w
for mode in check audit;do
    printf '%s\n' *.json | xargs -P "$jobs" -n1 bash -c 'python -IB check.py "$0" "$1" >"$D16_WINDOW/$1.log"' "$mode"
    cat "$w"/*.json.log | diff -u "$mode.log" -
    echo "$mode passed"
done
