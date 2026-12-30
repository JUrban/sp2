# A dispersion inequality for nearly two-distance sets

[Five-page paper](spread.pdf) · [LaTeX](spread.tex) · [Plan and context](plan.md)

* **Every 87 points in $\mathbb R^{16}$ have a squared distance outside $[4,4.1]\cup[6.4,6.5]$.** No common sphere or separation hypothesis is needed.
* For 90 or more points, the root mean square deviation of their squared distances from the nearer of 4 and 6.36 is greater than 0.052. For 100 points and a second target anywhere from 6.35 to 6.4 it is greater than 0.05. A weighted version is on page one. These statements also limit configurations with some exceptional pairs.
* Theorem 2 gives the inequality in any dimension for targets forming any finite arithmetic progression. The matrix of squared distances becomes low rank after centering. The bordered determinant controls the nonzero eigenvalues of its rounded approximation. We strengthen the integrality argument by counting nonzero minors using the minimum support of a dependence. The binomial factor matters even when many eigenvalues are exactly zero.

## Verification

Use Python 3.10+ and the standard library in this directory.

~~~sh
set -eo pipefail
python -ISB spread.py | diff -u spread.log -
python -ISB cross.py | diff -u cross.log -
~~~

[First check](spread.py) · [Log](spread.log) · [Independent check](cross.py) · [Log](cross.log). The first calculation uses a rational lower bound on a root and minimizes two quadratic forms. The second uses the contrary assumption to upper bound a determinant, with subdivision of the continuous interval. Both check every possible nullity in each case on page five. The proof of the general inequality uses no computation.

## Relevance to contacts

If $x,y,z$ are unit vectors in a kissing configuration, weight $y,z$ according to their products with $x$. Apply (0.2) with $y,z$ rescaled to radius two. Its cost on their inner product $t$ is $64\min((t-1/2)^2,(t-0.205)^2)$. This is a linear inequality on triple frequencies for any weights in $[0,1]$. It limits some concentrations seen in a trial angular search. In a first-order numerical reoptimization the solver could apparently move the peaks cheaply. There is no new bound on the kissing number or density here.
See [reoptimization trials](trials/README.md) for the numerical test, including a screening argument for larger groups and the centered harmonic matrix tests.
