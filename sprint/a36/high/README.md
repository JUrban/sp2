# Contracted scalar projection above dimension 4096

The [upper bounds](bounds.csv) are strict bounds on the occupied fraction of arbitrary equal-ball packings. The 78 witnesses cover all 8,192 dimensions from 4097 through 12288. In this range the largest ratio of a printed upper endpoint to the [a35 table](../../a35/results.csv) at commit cdae7e9 is less than 0.844307. The mean ratio is approximately 0.57528. See [the comparison](compare.log).

The [proof](proof.md) uses scalar spherical harmonics and [the logarithmic annular weight](../radial.md). Each [row](certificates.csv) gives one polynomial in a representative dimension $N$. After moving to a lower dimension $N-d$, replace $t$ in the polynomial by $t\exp(-ad/N)$ before projecting. The transform raises the angular threshold and changes the diagonal and spherical mean. A cumulative-sum recurrence and a componentwise exponential remainder bound check the full spherical spectrum after each step. Each one of these checks then covers up to four successive dimensions by restriction, with a separate radial calculation and separate angular means in every dimension.

The verifier computes the full spherical projection from monomials for 78 witnesses, then checks 1,987 further contractions by the cumulative-sum recurrence. The longest row covers 119 consecutive dimensions. The seven [generation runs](timing.csv) took about 67 CPU minutes in total, including the rigorous checks and support searches. This excludes the preliminary multiplier fits, exploratory runs and independent audits.

## Replay

From the repository root in the existing Python environment, the replay needs python-flint. Assertions must be enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 6 venv/bin/python sprint/a36/high/replay.py
taskset -c 6 venv/bin/python sprint/a36/high/compare.py
taskset -c 6 venv/bin/python sprint/a36/high/audit.py sprint/a36/high/certificates.csv -1
taskset -c 6 venv/bin/python sprint/a36/high/sample.py
~~~

Each printed endpoint passed the full checks in [contract.py](contract.py) when generated. The first command repeats them from the serialized coefficients. The second matches the serialized bounds to the printed table and compares them with a35. The third is a separate slower check of the coefficient transform on three sampled pairs of dimensions. It gives [this output](audit.log). The fourth command gives a [short replay](sample.log) of 286 dimensions covering all three multiplier formulas.

[A separate implementation](../../a58/contractions.md) uses alternating series brackets and directly projects every spherical coefficient again at the largest contraction in each group. Its [inventory checker](../../a58/high_inventory.py) matches replay receipts to the exact inputs by digest. The [additional receipts](extra.log) here cover dimensions 11821 through 12169 using that implementation. The following command reconciles those receipts with the final bound table and checks the comparison of every printed decimal by exact fractions.

~~~sh
taskset -c 6 venv/bin/python -B sprint/a58/high_inventory.py --log sprint/a36/high/extra.log
~~~

## Search

These commands are optional and also require NumPy and SciPy. A change to a numerical optimizer can change the support and multiplier proposals. All proposed polynomials require the rigorous checks.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 6 venv/bin/python sprint/a36/high/fit.py 4350 6100 8000
taskset -c 6 venv/bin/python sprint/a36/high/generate.py 4097 5000 .341 4 104 .693 new1.csv first second wide
taskset -c 6 venv/bin/python sprint/a36/high/generate.py 5001 6400 .341 4 120 .765 new2.csv second wide
taskset -c 6 venv/bin/python sprint/a36/high/generate.py 6401 8192 .34 4 136 .77 new3.csv third second wide
taskset -c 6 venv/bin/python sprint/a36/high/generate.py 8193 10000 .339 4 136 .82 new4.csv third second wide
taskset -c 6 venv/bin/python sprint/a36/high/generate.py 10001 11000 .338 4 136 .825 new5.csv third second wide
taskset -c 6 venv/bin/python sprint/a36/high/generate.py 11940 12288 .338 4 136 .84 new6.csv third second wide
taskset -c 6 venv/bin/python sprint/a36/high/generate.py 11001 11939 .338 4 119 .856 new7.csv third second wide
~~~

The fit uses multipliers depending polynomially on the normalized residual Laplace eigenvalue, in [the earlier coefficient convention](../direct.md). At each sample size the two angular tests use $d=0,124$ and $a=0.342$. The linear programs combine all samples so far. We took the first solution printed at each stage, rounded to eight decimal places, and added 0.04 to the top left entry. In the generation sweep a prospective row ends at its first failed check or comparison. Only its fully verified prefix is saved.

The table concatenates the generated rows in descending order of representative dimension. The last two sweeps split the interval at 11940 to fit wider groups of up to 119 dimensions toward the lower end. At dimensions up to 6400 the proposed graph supports come from [the earlier search](../common.py). Beyond 6400 we reduce the maximum second row to the nearest integer to $4+0.0018N$ before the numerical support search. This limits the number of auxiliary polynomials in the scalar recursion.
