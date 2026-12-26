#!/bin/bash
# From the repository root.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v 1700000
runner() {
    taskset -c 10 venv/bin/python "$@"
}
runner - <<'PY'
import os, sys, importlib.metadata as m
assert __debug__ and os.sched_getaffinity(0) == {10}
print(sys.version)
for pkg in ("numpy","sympy","python-flint"):
    print(pkg, m.version(pkg))
PY
for file in constructions/kummer26/verify_supercells.py sprint/a10/{patch,codes,leech,antipodes}.py sprint/a17/check*.py; do
    echo "$file"
    runner "$file"
done
