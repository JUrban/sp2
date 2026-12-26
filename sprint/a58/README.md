# Independent audit of the a36 sphere packing certificates

**Result.** Independent scalar verification passed for all **10,722 strict upper bounds in dimensions 279 through 11000** in [a36](../a36/) and [a36/high](../a36/high/). These are bounds on the occupied fraction for arbitrary congruent ball packings. They are safe candidates for the exact decimal minimum in the sprint table. The audit also covers the separate [119-dimension example](sample12288.csv) from 12170 through 12288. It makes no independent replay claim for the intervening dimensions.

## Primary table

All **3,818 strict density endpoints in dimensions 279 through 4096** pass the independent scalar test. The [exact inventory](inventory.log) also matches every reported decimal in [a36/bounds.csv](../a36/bounds.csv) to the expanded witnesses. These rows can enter the minimum over verified candidates. In dimension 279 the [a18](../a18/results.csv) candidate is already stronger. The 497 auxiliary graph pilot endpoints also pass the scalar test, and the primary values improve all of them.

| File | Dimensions | Witnesses | Minimum relative accuracy in the projection sign test |
|---|---|---:|---:|
| [Single polynomial per dimension](modal.log) | 279–1350 | 1,072 | 227 bits |
| [Shared polynomials](batches.log) | 1351–4096 | 916 | 195 bits |
| [Auxiliary pilot](pilot.log) | 3600–4096 | 497 | 195 bits |

An early trial file had weaker upper bounds than a06 in dimensions 1352, 1355 and 1358. The author and I identified the comparisons during assembly. The author revised 19 witness groups. All results here use the final files, including a complete replay of the revised grouped table. The [separate sample](sample.log) checks the original implementation on 22 witnesses with 44 printed endpoints including the three revised dimensions.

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

## Contracted polynomials

[The high-dimensional inventory](high_inventory.log) confirms all 6,904 strict endpoints from 4097 through 11000. Every decimal expanded from the 67 witness rows matches the corresponding entry in the printed table. The maximum ratio to the a35 printed values occurs at dimension 10433 and is strictly below 0.822096. A [separate large-degree example](contractions.md#large-degree-example) passes in all 119 dimensions from 12170 through 12288. It has its own archived witness and receipt.

[The merged-table check](merged.py) traces entries attributed to a36 back to the independent witnesses, checks their decimal strings and rounding of reported improvements, and lists dimensions where a checked candidate beats the current merged value. Its output can change while the sprint table is being assembled.

The [contraction review](contractions.md) covers the higher-dimensional transport in [a36/high](../a36/high/). [The separate implementation](higher.py) brackets the matrix exponential by alternating partial sums and directly recomputes all spherical coefficients after the last contraction in each group.

For a fresh arithmetic replay, choose a new log path. The incremental checker skips rows whose exact input data already occur in that log. The [reconciliation command](high_inventory.py) matches the log to the final certificates and printed table. Omitting its log argument checks the [recorded verification](contracted.log).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 11 venv/bin/python -B sprint/a58/replay_high.py --log sprint/a58/fresh.log
taskset -c 11 venv/bin/python -B sprint/a58/high_inventory.py --log sprint/a58/fresh.log --require-all
taskset -c 11 venv/bin/python -B sprint/a58/operators.py
taskset -c 11 venv/bin/python -B sprint/a58/merged.py
~~~
