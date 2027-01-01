#!/bin/bash
# Run in the directory containing this script. Only the optional final
# packing application uses the modular results in the earlier papers.
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
rank=../../../defect/interpolate/full/even/quad/reverse/rank
(
    cd "$rank/sums"
    for job in small sections check audit
    do
        python3 -ISB "$job.py" | diff -u "$job.log" -
    done
)
for job in sections alternate
do
    g++ -O3 -std=c++20 -Wall "$job.cpp" -o "$tmp/$job"
done
for k in 2 3 4 5 6
do
    "$tmp/sections" "$k"
done | diff -u sections.log -
"$tmp/alternate" | diff -u alternate.log -
python3 -ISB pay.py | diff -u pay.log -
python3 -ISB audit_prices.py | diff -u audit_prices.log -
echo 'All rank-ten arithmetic checks passed'
