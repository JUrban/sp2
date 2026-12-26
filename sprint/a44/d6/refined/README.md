# Recovering more of the six-dimensional crop volume

For every nonempty finite set $X\subset\mathbb R^6$ of minimum distance at least two,
$$
 \frac1{|X|}\left|\bigcup_{x\in X}B(x,R)\right|
 \ge R^6 V-t/2+0.004360481278
 >12.912652626090513,
 \qquad R^2=1.67,\quad V=\pi^3/6 .
$$
Here $t$ is Li's last diagonal entry in $M_0$, as in [a45](../../../a45/README.md). The resulting strict density bound is **0.400205359014182** from the crop, or **0.400173342585461** with the [exterior theorem](../../../a19/README.md).

The [unmodified witnesses](BASELINE.md) yield 0.400196483460530 with the exterior theorem. The larger improvement here uses the same Li and a45 matrices with new scalar weights on their rational rank-one summands. The 79-neighbor case benefits most because two full Li shells are available for this comparison. The limiting case becomes 78 near neighbors and a single middle neighbor in the second radial segment. A second improvement comes from the positive error in averaging several completed squares with different anchor directions.

## Replay

From the repository root, with assertions enabled, NumPy, python-flint and the [pinned Li data](../core.py), run

~~~sh
venv/bin/python -B sprint/a44/d6/refined/proof.py --full
venv/bin/python -B -c 'from sprint.a19.certify import verify; verify(6)'
~~~

[The checker](proof.py) includes the [earlier audit](../README.md), the unmodified calculation and the new comparisons. Omitting `--full` takes Li's pair and triple signs as inputs and checks the remaining inequalities. The second command is only for the exterior factor. The [full replay](full.log) and [local replay](proof.log) record the four additional file hashes and all count bounds. The [exterior replay](exterior.log) verifies the independent factor. The numerical search has no role in the verification.

## Available charges

Use the [finite-star comparison](../../../a45/README.md#1-keeping-the-slack) in millionths. At each center let $n$ count neighbors at distances $[2,2.02]$ and $m$ those at $(2.02,2.25]$. Keep all the [transfer and clique payments](../LIFT.md), including $0.009$ per near pair and $6000\mathcal E$ for the sum $\mathcal E$ of near radial excesses above two. Keep the three-clique residual $0.0232$ and the reduction of the near triple slack to $\sigma$ from [the joint inequality](../../../a45/JOINT.md). The available Li quadratics $Q_3(Y_j)$ remain separate.

Increase a45's angular charge $q$ from 50 to 51 on $[-1,-0.91]$ and from 4 to 4.4 on $(-0.91,-0.87]$. These direct tests retain the uniform $0.009$ and use no clique payments, which vanish on both intervals. For a near-middle pair whose middle length is at most $2.11$ we also have 2 at cosines below $0.31$. At larger cosines use the original 90, which covers 2. The new direct tests involve no transfers. Indeed every triangle with all three sides at most $2.25$ has all cosines above $0.36$. Thus the [earlier transfer proof](../../../a45/PAIRS.md) is unchanged.

## Angular estimates

Write $S$ for the $k$ near directions tested. Choose an initial list $I$ of Li shells such that each $Y_j$ on the list **equals the whole set** $S$. Use the following checks, with tolerance $\varepsilon$ per triple.

| $k$ | $I$ | $\varepsilon$ | Lower bound | Scalar weights |
|---:|:---|---:|---:|:---|
|77|empty|0.000180|2104|[free77](free77.json)|
|78|empty|0.000425|2219|[free78](free78.json)|
|78|first|0.000020|2371|[first78](first78.json)|
|79|first and second|0.001500|3355|[both79](both79.json)|

As in the [D5 angular argument](../../d5/METHOD.md#signed-three-point-test), use signed coefficients $F_l$ of a degree-twelve symmetrized polynomial $W$. Write $b_l$ for the Chebyshev column through degree $12-l$ and $G_l^d$ for the normalized spherical polynomial in dimension $d$. For a triple of pair cosines $(x,y,z)$ put
$$
 W(x,y,z)=\frac13\sum_{\rm cyc}\sum_{l=0}^{12}
 b_l(x)^\top F_l b_l(y)
 ((1-x^2)(1-y^2))^{l/2}
 G_l^5\left(\frac{z-xy}{\sqrt{(1-x^2)(1-y^2)}}\right)
$$
by polynomial continuation. The corrected blocks are required to satisfy
$$
 F_l+10^6\sum_{j\in I} C_{jl} B_{jl} C_{jl}^\top\succeq 0 .
$$
Here $C_{jl}$ expresses Li's Legendre basis in $b_l$, with zero padding, and missing blocks are omitted. For fixed anchor the projected harmonic kernel is positive semidefinite by harmonic positivity on the orthogonal sphere. Hence the sum of $W$ over ordered triples of indices divided by six, including repetitions, plus $10^6\sum_{j\in I}Q_3(Y_j)$ is nonnegative.

Put
$$
 P(u)=W(1,u,u)+r+\sum_{l=1}^{14}g_l G_l^6(u),
 \qquad h=W(1,1,1)/6+\tfrac12\sum_l g_l ,
$$
with $g_l\ge0$. [The angular checker](signed.py) verifies the inequality
$$
 W(x,y,z)+\frac1{k-2}\sum_{u\in(x,y,z)}(P(u)-q(u))
 \le\sigma(x,y,z)+\varepsilon.
$$
It uses the same [two degree-twelve Bernstein comparisons](../INTEGER.md#joint-angular-test), interpolation with one-sided residual and integer subdivision as before. Both values are checked at each charge cut. The sum over all unordered distinct triples counts each pair $k-2$ times. In the full ordered harmonic sum, division by six leaves each repeated pair term $W(1,u,u)$ once and each singleton $W(1,1,1)/6$ once. Add half the ordered pair sum for $g_l$, also nonnegative. It follows that
$$
 10^6\sum_{j\in I}Q_3(Y_j)+\sum_{i<j}q(u_{ij})+\sum_{i<j<s}\sigma_{ijs}
 \ge \binom k2 r-kh-\binom k3\varepsilon.
$$

### Reconstructing the coefficients

Convert [a45's degree-eleven matrices](../../../a45/joint11.json) and Li's three layers to the Chebyshev columns above, scaling the Li matrices by $10^6$. In the first three families, namely a45 and Li's first two layers, successively remove the rank-one term $D_{:i}D_{:i}^\top/D_{ii}$ from the current matrix $D$, for each index $i$ in the unpadded block. Each pivot is positive and the final remainder is checked to be zero. Sum the removed terms using weights in file order, first by family, then harmonic degree, then pivot. The fourth family uses one weight per full block. Every entry of a weight file is divided by $10^{12}$. Of the 236 entries, $78,91,45,7$ are used for these respective families and the final fifteen give $g_1,\ldots,g_{14},r$. Weights are nonnegative except in the layers from $I$, where the minimum allowed is $-1$.

Round each matrix entry down to a multiple of $10^{-12}$ and add $(14-l)10^{-12}$ on the diagonal of degree $l$. The checker proves positivity of each **corrected** rounded matrix by the characteristic polynomial and uses the rounded $F_l$ in all angular tests. The optional [search script](search.py) starts from a45's coefficients and original pair charges. A linear program on sampled triples gives new weights. A grid search, a separate scan of the Gram boundary and coordinate ascent find additional constraints. The search leaves the two negative-cosine price increases for exact verification. To regenerate a weight file with SciPy, choose a fresh output path and run, for example,

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  venv/bin/python -B sprint/a44/d6/refined/search.py first78 trial.json
~~~

The other case names are `free77`, `free78` and `both79`. All four sets of weights reproduced byte for byte with Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and python-flint 0.9.0. Numerical search results may depend on the platform and solver versions.

## Marked estimates and variance

Use the [tangent comparisons](../../../a45/README.md#2-tangent-inequalities) and their [exact constants](counts6.py). With one mark at price 90, the new checker increases the required floor by $0.03999$ millionths both at the mark and on each near neighbor, keeping the slope $6000$. For exactly 78 near neighbors this adds $79\cdot0.03999$.

When averaging $b$ marks at price 270, let $s$ of them lie in $(2.02,2.14)$. These $s$ comparisons all use row 3, numbering [the rows](../../../a45/small.json) from zero. For harmonic degree $l\in\{1,\ldots,6\}$ write $c_l$ for this row's column, $Y_l(v)$ for the unit harmonic feature at direction $v$, and
$$
 U_l=\sum_i A_l^{1/2}\phi(d_i)\otimes Y_l(v_i),\qquad
 w_{la}=A_l^{-1/2}c_l\otimes Y_l(v_a).
$$
The discarded square at mark $a$ is $\|U_l-w_{la}\|^2/2$. For $s\ge1$ the variance identity gives
$$
 \sum_a\|U_l-w_{la}\|^2\ge\frac1s\sum_{a<a'}\|w_{la}-w_{la'}\|^2 ,
$$
where both sums are on the $s$ marks. Their pair cosines lie in $[-1,0.62]$, on which the checker proves
$$
 H(u)=\frac{10^6}2\sum_{l=1}^6 c_l^\top A_l^{-1}c_l\,(1-G_l^6(u))\ge330 .
$$
Thus the average of all $b$ marked estimates gains at least $330\max(0,s-1)/b$. The other marks retain their individual constants. The checker minimizes over $0\le s\le b$.

## Count cases and density

* For $m\ge6$ average six marks at price 270. A pair of marks then costs at most 90. For $3\le m\le5$ and $n\ge58$ average three marks, deduct 270 and include the 58-direction angular and uniform terms. Both averages include the variance gain. At $n\le57$ in this latter middle range use the radial test at 78 with at most five middle deductions.
* The cases $m\le2,n\le74$, $m=2,n\ge75$ and $m\le1,n=75,76$ use the [unmodified comparisons](BASELINE.md).
* At $n=77,m\le1$ use the free 77 test and the radial row at 78. A middle neighbor up to $2.11$ costs at most 1150 in this row, with at least $2\cdot77$ available on its near-middle pairs. Above $2.11$ the radial cost is at most 1000. Thus a deduction of 1000 always suffices.
* At $n=78,m\le1$ use the free 78 test when a mark is below $2.14$. Otherwise $Y_0$ equals the near set since a radius exactly $2.14$ is outside it. Use the first-shell test. With a mark use its price-90 comparison and the extra floor. Without one use the radial test at 78.
* At $n=79,m=0$ both $Y_0,Y_1$ equal the near set. Use the two-shell test and the radial row at 79. At $n\ge79,m=1$ the original degree-eleven test on 79 directions and the marked test suffice.
* At $n\ge80,m=0$ use the radial row at 80. On 80 near directions average the original unsigned degree-eleven bound over subsets of size 79 and multiply by $80/78$. This counts each pair once and each triple with coefficient $77/78\le1$. The unused part of $\sigma$ is nonnegative.

At sizes 77 through 80 include the uniform gain and the [clique comparison](../LIFT.md) on the selected set. Its derivation is independent of the size and the main term is quadratic in that size. The checker evaluates it at 80 by exact quadratic extrapolation from 77 through 79. In all cases the clique residual uses only the portion of the near triple slack beyond $\sigma$.

At the limiting count the price-90 row in the second middle segment gives $1399.5159012\ldots$, the extra floor gives $3.15921$, the signed test gives $2371.5083977\ldots$, the clique comparison gives $559.2707693\ldots$ and the uniform pair price gives $27.027$. The exact sum exceeds $4360.481278$.

Finally sum over the finite set, as the triangle transfers apply in aggregate. The cropped Voronoi cells partition the union up to null sets. The [growing-window and periodic argument](../../../a45/README.md#5-numerical-verification-and-density) now applies, using the exterior fraction $1/12500$ only in the second bound.
