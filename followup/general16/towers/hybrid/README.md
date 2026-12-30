# Fourier certificates for mixed binary and Euclidean packings

[Three-page proof and table](hybrid.pdf) · [LaTeX source](hybrid.tex) · [Initial plan](plan.md) · [Angular alternative](arcs.md)

Use minimum distance two in dimension sixteen. If every center is in one of two independently placed copies of $\mathbb Z^{16-d}\times\mathbb R^d$, then the density is at most the Barnes–Wall density times the following factors. These are upper bounds for restricted classes. The Barnes–Wall value is achievable within the class for every row.

| Free real coordinates | Upper factor from this method |
| --- | --- |
| 2 | 1.00000000016400 |
| 3 | 1.00000227542119 |
| 4 | 1.01857322275852 |
| 5 | 1.06123618772459 |
| 6 | 1.13236610487081 |
| 7 | 1.21879139694306 |
| 8 | 1.31105086018858 |

For two coordinates the [geometric proof](../arcs/README.md) gives **one exactly**, also allowing sufficiently small movements in the other fourteen coordinates. No claim of optimality is made for the numerical choices here.

## Exact checks

With assertions enabled, run in this directory

~~~sh
python -ISB verify.py | diff -u verify.log -
python -IB independent.py | diff -u independent.log -
diff -u <(grep '^Squared ratio' verify.log) <(grep '^Squared ratio' independent.log)
~~~

The first uses Python 3.10+ and the standard library only. It checks all signs on half-lines by dyadic subdivision with integer Bernstein coefficients. The second needs SymPy and uses a separate recurrence and real-root counting. Both run all seven data files and the earlier degree-19 planar example `plane.txt`. A filename argument restricts either check to one file. Run the comparisons in Bash with `set -eo pipefail` so all failures are visible.

## Finding candidate coefficients

[explore.py](explore.py) is optional. It uses NumPy and SciPy. It starts with a grid, inserts candidate negative minima found by eigenvalues of multiplication by the variable modulo the derivative, and minimizes a combination of the objective and coefficient movement in scaled coordinates. Different starts, step counts, penalties and tolerances gave the certificates. The following is an example of a fresh search in two dimensions.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python explore.py grid demo --d 2 --degree 19 --eps 1e-10
python explore.py reduce lower --start demo --steps 17
python explore.py repair result --start lower --eps 1e-11
python -ISB verify.py result.txt
~~~

For three dimensions use `--d 3 --degree 27` and all fourteen rows. Sampled optima can go below one and the numerical tests for stationary points can miss violations. In particular late-stage repairs may change the result materially. Only use the rounded text file after the exact checks. The stored certificates stand on their own and need no numerical reproduction.
