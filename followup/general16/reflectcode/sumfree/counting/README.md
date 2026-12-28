# Counting short vectors in the full parity quotient

[Seven-page paper](counting.pdf) · [LaTeX](counting.tex) · [Common sums](../../singleline/README.md) · [Triangle-free criterion](../README.md)

Let $M$ be a full lattice in dimension sixteen. Put a label on each vector by reduction modulo $2M$. Write $S$ for the labels of vectors of length strictly between zero and two. The rank $r$ in this theorem is the dimension of their span in **the full quotient** $M/2M$. Short lines are antipodal pairs, counted once.

**Theorem.** A packing with periods $2M$ occupying more than a quarter of $M$ has density at most $\pi^8/(16\cdot8!)$ whenever $r\le9$. All squared distances at equality are even. This uses the [companion lattice theorem](../../../../solo16/single/README.md) only when $S$ has no odd relation. In particular the rank condition does not follow merely from having a low-dimensional presentation with larger period lattice.

If $S$ does have an odd relation, the volume per site in this range is strictly above **16.08** independently of lattice optimality. A second argument covers the shortest odd lengths $m=9,11,13,15$ whenever $r\le m+1$. The last section gives the following necessary conditions for any packing at or above the target with occupancy above one quarter and an odd relation.

| Shortest odd relation | Minimum rank | Minimum number of short lines |
|---:|---:|---:|
| 5 | 10 | 82 |
| 7 | 10 | 47 |
| 9 | 11 | 28 |
| 11 | 13 | 21 |
| 13 | 15 | 25 |

The proof of the rank bound first rules out **seven labels in a binary cube of eight** by real sums and differences. At rank nine a count of intersections in a quotient gives at most 103 short lines. The labels of lines of squared length below three have distinct sums on unordered pairs of different labels, so there are at most 32 of these. These two counts enter the proof as separate terms. The other cases use a common direction of stretch for one row of labels.

## Proof checks

Run with Python, NumPy and python-flint, assertions enabled, from this directory. The programs use the arithmetic routines in the parent directory and one level above that. All bounds use the same normalization as the [triangle-free proof](../sumfree.pdf). The allowance is paid once per short line, with an extra amount below squared length three in [split.json](split.json). In [counted.json](counted.json) that extra amount is zero.

~~~sh
python -B verify_count.py split.json
python -B verify_count.py counted.json
python -B verify_count.py split.json --fine --full
python -B verify_count.py counted.json --fine --full
~~~

[First log](split.log) · [Finer run](split-fine.log) · [Single allowance](counted.log) · [Finer run](counted-fine.log). These omit runtimes. The first number from the shared scalar test excludes the allowances, so use the subsequent lines with the specified counts for the theorem. See [the common stretch](../../singleline/README.md) for the other checks used in Section 6.

## Optional searches

[Search](search.py) uses SciPy, NumPy, CVXPY, CVXOPT, the earlier numerical routines and a C++ compiler. [One allowance](search-counted.log) and [two allowances](search-split.log) record the searches. Replaying a single solve at the final meshes reproduced both integer arrays here, including on a clean extraction.

~~~sh
export PYTHONPATH=../../../../solo16:../../../../solo16/translates/search
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -ffast-math -O3 -march=native -fPIC -shared ../search/more.cc -o ../search/more.so
export ST=2.3e-6 TP=5.e-9 TR=1.7e-7 AB=2.e-7
LINES=26 REPLAY=counted python -B search.py trial
LINES=22 TOTAL=56 REPLAY=split python -B search.py trial2
python -B export.py trial.npz trial.json
python -B export.py trial2.npz trial2.json
cmp counted.json trial.json
cmp split.json trial2.json
~~~

Omitting REPLAY starts iterative exchange. Use INIT=../search/wh6 DENSE=51 IT=24 REFINE=13 for a first search with one allowance, REFINE=12 with two. The output may depend on the numerical environment. All results of optimization need separate exact verification.

## Without prescribed periods

[Section 7](counting.pdf) proves that a lattice has no short triangle exactly when its short labels in the full parity quotient omit zero and are sum-free. The geometric bounds therefore do not need a binary code. For instance, if this triangle condition holds and the short labels have rank at most nine, any separated subset of upper occupancy at most $5.03894/16$ has density strictly below Barnes–Wall. For shortest odd length $7\le m\le15$ with $r\le m+1$, upper occupancy at most $12.652/32$ suffices. These are assertions about subsets of the indicated ambient lattices. They do not impose an occupancy bound on arbitrary packings.
