#!/bin/bash
# Run from /project using bash. Reads witness tables in place.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
date -u
for f in weighted/verify sprint/a03/{verify,audit,compare} sprint/a06/{verify,audit,compare}
do
    echo "$f.py"
    if test "$f" = weighted/verify
    then
        taskset -c 11 venv/bin/python "$f.py" | tail -n 1
    else
        taskset -c 11 venv/bin/python "$f.py"
    fi
done
date -u
