# Independent audit of the a36 sphere packing certificates

The [scalar checker](check.py) reconstructs witnesses from the a36 data with a different elimination order and a symmetric solve. It verifies all positivity conditions, both radial endpoints and a strict inequality against each printed decimal. Its [mathematical details](scalar.md) include a projection recurrence from self-adjointness, differentiation in the cosine variable, and a radial parameter recovered directly from the target decimal. The [representation review](representation.md) checks the angular derivation and gives an independent proof of the auxiliary tridiagonal rotation recurrence.

## Verification method

The [standalone checker](check.py) consumes the CSV witnesses and, for groups, the coefficient arrays as literal data. It requires python-flint and standard Python libraries. It runs no numerical optimizer and imports no a36 functions. The [separate comparison](sample.py) does import the original routines. It checks representative monomial and Taylor coefficients, angular bounds, and the original directed decimal rounding against the certificates.

From the project root, with assertions enabled, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 11 venv/bin/python -B sprint/a58/check.py modal.csv > sprint/a58/modal.log
taskset -c 11 venv/bin/python -B sprint/a58/check.py certificates.csv > sprint/a58/pilot.log
taskset -c 11 venv/bin/python -B sprint/a58/check.py batches.csv > sprint/a58/batches.log
taskset -c 11 venv/bin/python -B sprint/a58/sample.py > sprint/a58/sample.log
taskset -c 11 venv/bin/python -B sprint/a58/inventory.py
~~~

The [inventory](inventory.py) checks file hashes against the standalone replay logs, verifies that grouped bounds expand in descending dimension order, and compares printed decimal values exactly. Timing and the reported location of the smallest observed sign margin are diagnostic only.
