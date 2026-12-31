# What if different radii are present at a site?

These are initial sampled comparisons. The [eventual proof](../../../../angular/atoms/README.md)
uses a single radius, an integer size, exact marginals and all degrees.
The calculations here do not certify bounds or feasibility.

At squared radius $4+h_i$ take $p_i=(1-h_i/2)^4$ and let $n_i$
be the number of neighbors of this type. Write $N=\sum p_in_i$
and $A_i=p_i n_i/N$. Store ordered pair masses $Z_{ij}(t)$ for
distinct labels at angular product $t$, weighted by $p_i p_j/(CN)$
with $C=8000$, using one orientation for the upper triangle of a
symmetric matrix. The center matrices are
$$
 M_l=\operatorname{diag}(p_i A_i)+C\sum_t Z(t)P_l^{16}(t).
$$
For an actual star $M_0=N A A^\top$. Dropping this equality but
retaining positive semidefiniteness in degrees 0 to 16 allows
maximizing the sum of all entries of $M_0$ with linear constraints.
A count with weights $p_i q_i$ and allowance $B$ gives
$M_0 q\le B A$ componentwise.

The [single-radius LP](lp.py) gives [sampled estimates](lp.log)
including 8313.78 at contact, 8024.55 at $h=.1$, and 7151.39 at
$h=.3$, after weighting. In the [mixture model](model.py) the 11
radial labels give the following [sampled results](base.log).

| Options | Last estimate | Interpretation |
|:---|---:|:---|
| 0 | 8312.79 | only center moments |
| a | 8226.96 | also the three short linear estimates |
| ab | 8169.44 | also three hypothetical estimates through width $1/3$ |
| abcde | 8166.83 | also optimistic ball counts, angular caps and directional constraints |

In the last rows almost all the weight moves to just two radii
with $h=0,.3$. Thus a test on the single-radius curve can miss the
difficulty even in a simple relaxation. The [density comparison](../transfer/README.md)
explains the relevance of the fourth power.

[Three angles](color.py) adds distinct triple orbits, using symmetry
also under equal-label permutations. For fixed $N$ their masses are
in units $p_ip_jp_k/(CN(N-2))$ and include all orientations. We impose
the pair totals after summing over a third distinct index and require
$M_0{\bf1}=N A$. The orbit weights project to positive matrices at
each marked type. The features are Chebyshev polynomials in the
angular product, times the usual powers of the projected length, with
additional features split by radius through lower degrees. See
[coupling functions](couple.py). With SIG set, we fix $A$, require
$M_0=N A A^\top$ and prescribe all third-label totals separately.

**Failure check.** The [first](cm1.log) and [third](cm5.log) stored
examples miss the rank-one condition by 959 and 25 in Frobenius
norm respectively. Even the [second](cm2.log), which imposes SIG
and approaches this condition, would require a noninteger population
2816.06 on the second radius. The solver gives equality residuals,
and some denser grids returned numerical errors. We did not rely on
these fits. The [diagnostic](inspectx.py) and [output](inspect.log)
are useful for detecting the mismatch.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B lp.py
H=0,.025,.05,.1,.15,.2,.3,.4,.5,.75,1 GRID=181 python -uB model.py 0 a ab abcde
export H=0,.3 BASE=1 EXTRA=1
N=7550 DEPTH=5 K=9 GRID=15 SAVE=trial1 python -uB color.py abd
N=7350 DEPTH=5 K=9 GRID=15 SAVE=trial2 SIG=.8,.2 python -uB color.py abd
N=7390 DEPTH=7 K=11 GRID=19 SAVE=trial5 TOL=1e-6 python -uB color.py abd
python -B inspectx.py cm1abd.npz cm2abd.npz cm5abd.npz
~~~
