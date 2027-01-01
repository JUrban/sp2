#!/bin/bash
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
(
    cd ../../../defect/interpolate/full/even/quad/reverse/rank/sums
    for job in small sections check audit
    do
        python3 -ISB "$job.py" | diff -u "$job.log" -
    done
    echo 'PASS section, rank-six and rank-eight inputs'
)
for job in column proof auditroot
do
    python3 -ISB "$job.py" | diff -u "$job.log" -
    echo "PASS $job"
done
