#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.
ulimit -v 1750000
for job in sprint/a48/{low,propagate,triangle,graph} sprint/a11/{extension,triangle,rigid}; do
  echo "$job"
  taskset -c 9 venv/bin/python "$job.py"
done
