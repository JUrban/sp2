# Opposite diagonals in arbitrary packings

[Proof of a simultaneous inequality](plan.md) · [Refits](search/density.log) · [Numerical code](search/)

The inequality concerns four centers anywhere in a packing. Count quadrilaterals with four near-contact sides using a positive spherical polynomial at each diagonal. Products of four weights agree on exchanging the diagonals. The method permits opposite signs in the two counts.

## Does the inequality move the density calculation?

A single numerical fit at a frozen set of nodes for the [unrestricted density method](../tapered/README.md) gives the following. All entries concern the local optimization before radial comparison. The first column is the upper cutoff on the **excess squared distance at separation one** on each of the four sides. The choice of knots is 4 in all listed experiments with a cutoff.

| Excess | Sampled objective |
|---:|---:|
| Original | 0.0223277092 |
| .002 | 0.0223239326 |
| .004 | 0.0223250539 |
| .007 | 0.0223262745 |
| .009 | 0.0223272025 |

These numbers are **not upper bounds**. Neither separation away from the nodes nor continuous verification has been performed. Even the largest apparent gain is only about 0.017 percent. The extra radial nodes used by the new tests include knots of the interpolated costs. The purpose was to see whether to pursue a full calculation. The results weigh against doing so for this family alone.

In [search/](search/) with the [numerical dependencies](../tapered/README.md), run

~~~sh
TESTS="2 4 7 9" bash screen.sh
~~~

By default this tests just the first additional row. Use [the previous replay](../tapered/repeat.sh) for the baseline. The log also includes a small variant with knot choice 1 and cutoff .004. Floating-point results can vary. The cost $B$ is added to the single, radial and long-edge checks, with the original long-edge shares applied to the changed kernel. The local terms have the same factors as in the proof. The code for this step is [diagfit.py](search/diagfit.py).

## What motivated the refit?

The following diagnostics use squared distances at separation **two** unless stated otherwise. Run the Python files from [search/](search/) with NumPy and SciPy. Limit BLAS threads to one.

* [Nested probes](search/nested.py) integrate over positions of a ball whose radius increases through several thresholds. Restrict its center counts $n_i$ in successive radial bins by $a+\sqrt{kb}\le2$, where $w=1-r^2/2$ at the upper endpoint of each occupied bin, $a=\sum w$, $b=\sum w^2$ with multiplicities, and $k=\sum n_i$. Indeed the Gram matrix at the probe is bounded on nonnegative vectors by $2I-w\mathbf1^\top-\mathbf1 w^\top$, and the matrix subtracted has nonnegative entries. Also $k\le17$ below radius $\sqrt2$. Compute the predicted bin moments through degree three by integrating intersections of balls, using the [numerical multipliers](../tapered/profile.log). The objective is least possible total nonempty volume per site in a distribution with those moments. With eight radii through just below $\sqrt2$ it gave about [10.46](search/nested.log), below the 10.54 needed to reject that distribution. Only the represented triples are used. Missing triples and cutoffs for small masses make this a diagnostic.
* [The coarse diagonal table](search/opp.py) keeps ten distances from the sampled multipliers, with rounded populations and exact contact sides. Given pair mass $N_s$ and mass $V_s$ of ordered two-step contact paths with base $s$, use ordered quadrilateral masses $Q_{st}$. For degree $j>0$, $V_s+\sum_t Q_{st}P_j^{15}(1-t/(8-s/2))\ge0$. At degree zero require $V_s+\sum_t Q_{st}\ge\gamma V_s^2/N_s$. For an actual configuration $\gamma=1$ works by Cauchy. The [computed maximum](search/opp.log) at degree 16 drops from 0.968 to 0.774 with $Q_{st}=Q_{ts}$. This fixed support is far too restrictive to infer a gain after refitting. [policy.py](search/policy.py) tests the two signs with interpolated coefficients. Its [log](search/policy.log) reports a normalized cost. A negative value signals a separation on the sampled test.
* [Contact counts](search/graph.py) free the populations and maximize the mean number sharing a contact at a touching pair. With only the new symmetry, angular positivity and size constraints the [fit](search/graph.log) at mesh .1 is near 519. The [older marked bound](../mean280/marked/README.md) already gives a rigorous result below 513.
* [Several diagonals](search/multi.py) count a clique with a matching of prescribed diagonal lengths. Each additional vertex must touch all earlier vertices except its possible partner. The count is symmetric in the diagonals. In a link of dimension $d$ and squared radius $R$, adding a diagonal $s$ projects the remaining points into dimension $d-2$ at squared radius $R-(R-2)^2/(R-s/4)$, with the antipodal case handled separately. Impose angular positivity and the integer tangents $x(x-1)\ge 2mx-m(m+1)$ for the sizes of successive links. The [three-diagonal fit](search/ipm4.log) at mesh .25 on eight vertices has the same objective to four decimals as the four-vertex version. When maximizing size instead, the gain from four to nine vertices on mesh .5 is only about [3.56 contacts](search/nmulti2.log). [Distance gap trials](search/gaps4.log) give the same weak signal. Some trials stop after a fixed number of rounds even if further size inequalities are violated.

~~~sh
python -B nested.py
python -B opp.py
python -B policy.py
python -B graph.py
LP=highs-ipm DETAIL=1 python -B multi.py 4 8,3
CAP=10000 TARGET=n python -B multi.py 2 4,2 6,2 7,3 9,3
LP=highs-ipm python -B gaps.py 4
~~~

The last argument lists in the two multi.py commands are pairs of maximum vertex count and maximum number of diagonal pairs. The first argument is the reciprocal mesh spacing. The extended fits are screens only. A fixed support can miss a nearby feasible distance, and a feasible table need not come from points.
