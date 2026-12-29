# Finite sphere packings minimizing second moment

[Proof (7 pages)](cluster.pdf) · [LaTeX](cluster.tex) · [Matching lemma](matching.md)

Take $m$ points in $\mathbb R^d$ with mutual distances at least $\sqrt2$. For
$$
 \frac{4d}3 < m \le 2d,\qquad m\ge d+5
$$
the least sum of squared distances to the centroid is $m-(2d-m)/m$. Its only minimizer up to isometry is the subset of the cross-polytope consisting of $m-d$ opposite pairs and one vertex on each unused axis. Theorem 2 gives quantitative control of every near minimizer.

For unit balls (minimum distance two) double the answer. In dimension sixteen this covers $22\le m\le32$. A [sharper exchange argument](more/README.md) handles $m=21$ as well. The [earlier bounds](../cap/README.md) include $m=d+2$, with a different answer. [Two affine relations](../stress/README.md) handles $m=d+3$. None of these results asserts optimal density for infinite packings.

The [combined theorem](../finite/README.md) now includes the intermediate sizes and gives a shorter proof by deletion above $d+4$ for $d\le16$. See especially [the twenty-point case](twenty/README.md).

The main calculation uses a matching obtained by rounding the projection onto linear dependencies. On the orthogonal complement of the ones, the centered Gram matrix has rank at most $d$. A Schur complement must vanish. Convexity reduces the resulting inequality to 41 tests in one parameter $p=m-d$, for all $p\ge5$ at once. The proof uses [Edmonds' matching polytope theorem](https://www.epfl.ch/labs/disopt/wp-content/uploads/2018/09/matching_polytope.pdf).

**Reproduce the calculation** with the Python standard library.

```sh
python3 -ISB check.py
```

The checker expands integer polynomials by forward differences and verifies coefficient signs. See [check.log](check.log). With python-flint installed, run a second implementation using different coordinates and polynomial arithmetic, then compare the scaled margins.

```sh
python3 -B cross.py
python3 -B compare.py
```

The checks give [84 cases](cross.log) including relabelings and [328 cross-comparisons](compare.log). Both implementations are part of the same research project. The mathematics and the checkers await independent review. The [initial plan](plan.md) predates the final choice of lower bound on the contrast variables and the stability estimate.
