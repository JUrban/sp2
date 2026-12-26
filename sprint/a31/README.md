# Counting neighbors and overlapping caps in dimension five

**Update.** [The refined argument](PLUS.md) raises the surplus to $0.001145$ and gives an unrestricted upper bound of **$0.504377919559698$** with a19. Run **venv/bin/python sprint/a31/plus.py** for both levels of the calculation.

**Theorem.** For any finite $X\subset\mathbb R^5$ with distances at least two,
$$
\left|\bigcup_{x\in X} B(x,1.3)\right|
 \ge |X|\left(1.3^5 V-t/2+0.000870\right),
\qquad V=\frac{8\pi^2}{15}.
\tag{1}
$$
Here $t$ is the last diagonal entry of $M_0$ in [Li's D5 certificate][data]. In particular the parenthesis exceeds $10.43584184706035$, and the density of arbitrary congruent ball packings in $\mathbb R^5$ is **strictly below $0.504395245832234$**. With an independent lower bound $p$ on the fraction outside the crops for saturated periodic packings, multiply this ceiling by $1-p$. For example, $p=0.000008$ from [a19's flag argument](../a19/README.md) gives **$0.504391210670268$**. Equation (1) itself does not use a flag bound.

The numerical improvement in (1) is small compared with the gap to the $D_5$ packing. [Leaps in Bounds](https://leapsinbounds.org/constants/sphere-packing-5/) lists $0.5044372989922310$ as its literature comparison when checked on 26 December 2026. [Kravatskiy's pinned source](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82/research/vertex_transfer_20261225) and a19 both use stronger exterior estimates. We make no worldwide priority claim.

**Dependencies.** Use the dimension-five instance of [Li's Theorem 6.3][li], specifically its verified point, pair and triple inequalities (D), (P), (T). These numerical inequalities are external inputs. The project already [replayed the full package](../../REPRODUCE.md) with the [logged endpoint](../../flags/external/5/endpoint.log). Our independent checker reads the exact rational data, verifies the matrix signs anew, and checks all the *additional* inequalities below. It does not rerun Li's large original sign computations. Run from the project root with Python, python-flint and NumPy, with assertions enabled.

~~~sh
venv/bin/python sprint/a31/verify.py
~~~

[Replay log](replay.log). The finite checks use rational arithmetic except for interval evaluations of elementary functions and outward rounding in [the pair calculation](PAIRS.md). The fit used floating-point convex optimization with Bernstein constraints. Only the rational witnesses and their verifier are needed. [Search notes](SEARCH.md) describe how to regenerate candidates.

## Why count neighbors?

The [four-dimensional proof][d4] and [a08's refinement](../a08/GLOBAL.md) separate a neighbor count from a volume surplus. In dimension five the full-contact configuration has more than one possible geometry, and a single Voronoi cell can be [smaller than the lattice volume](../../geometry/root-cells.md). We instead apply that counting principle to Li's five-dimensional inequalities. Near equality in his *relaxed* calculation favors about 44.87 contacts and fractional populations on other shells. We use three observations.

* A center with an intermediate neighbor sees a positive loss after a triangle transfer. A spherical polynomial centered on just one such neighbor suffices.
* With no intermediate neighbor, the only troublesome integer count of near neighbors is 45. At that count the integer number of directions on one side of an angular threshold produces a further loss.
* At count 45 the directions must also produce many groups of four mutually close neighbors, unless there is already slack in the pair inequalities. Each such group contributes a fourth-order Bonferroni correction.

No bound on a kissing number, exact or approximate, is assumed.

## Accounting

Use unit balls. In the star of $x$ take all $y\ne x$ of $X$ with $d_y=|y-x|<2.6$ and direction $v_y=(y-x)/d_y$. Write $u_{ij}=v_i\cdot v_j$. Inside $B(x,1.3)$ each neighbor cuts a cap with height threshold $d_y/2$. Let $U_x$ be the union volume of these caps. The cropped Voronoi cells of the finite set partition the union in (1) up to null sets. Their volumes are $1.3^5 V-U_x$.

Use [Li's notation][li] for the pair kernel, nested shells and three-point blocks. See [the count proof](COUNTS.md) and [pair checks](PAIRS.md) for precise definitions. Let $Q_2,Q_3$ be his nonnegative quadratic sums and $D,P,T$ his signed summands. Write $J_x$ for the excess in using third-order Bonferroni to bound $U_x$ from above. Li's proof, retaining nonnegative terms and dropping the $-T$ terms, gives
$$
 t/2-U_x\ \ge\
 Q_2+\sum_j Q_3(Y_j) -\sum_i D(d_i)
  +\sum_{i<j}[-P(d_i,d_j,u_{ij})]+J_x.
\tag{2}
$$
The three $Y_j$ are the neighbors closer than $2.14,2.25,2.50$, respectively.

Classify star neighbors by radius. A near neighbor has $2\le d\le A=2.01$, a middle neighbor has $A<d\le B=2.28$, and a far neighbor has $B<d<2.6$. Distinct neighbors in each star mean different centers of $X$. Call an unordered pair of neighbors **eligible** when both are near or middle, at least one is middle, and $u\ge0.30$.

We may replace the pair sum in (2), after summing over all stars, by
$$
 0.000070\,\#\{\text{eligible pairs}\}
 +\sum_{\{i,j\}\ \mathrm{near}}\big[R(u_{ij})+W(u_{ij})\big]
\tag{3}
$$
per star. In the second term both sites are near. $R$ is a step function and $W$ pays for errors in counting cliques. [The pair proof](PAIRS.md) gives the functions and justifies the transfer by grouping the three corners of each triangle of centers. All terms in (3) are nonnegative. Let $S_x$ denote the right side of (2) with the replacement (3). We prove $S_x\ge0.000870$ at every center. The claim is about $S_x$, with $\sum_x S_x\le\sum_x(t/2-U_x)$.

1. With any middle neighbor, [the marked count](COUNTS.md#one-middle-neighbor) proves the bound. With none, [the radial count](COUNTS.md#no-middle-neighbor) proves it except at 45 near neighbors.
2. With no middle neighbor and 45 near neighbors, suppose $S_x<0.000870$. Put $e_i=d_i-2$ for the near neighbors, $\mathcal E=\sum e_i$, $E=\sum_{i<j}(u_{ij}-1/2)_+$ over near pairs. [The angular count](COUNTS.md#angular-count-at-45) proves
$$
 Q_2+\sum_j Q_3(Y_j)-\sum_i D(d_i)+\sum_{\mathrm{near\ pairs}} R(u)
 \ge 0.000550+0.03\mathcal E-\frac{0.12}{45} E.
\tag{4}
$$
3. [The four-clique estimate](CLIQUES.md) proves
$$
 J_x+\sum_{\mathrm{near\ pairs}}W(u)
 \ge 0.000320-0.03\mathcal E+\frac{0.12}{45} E.
\tag{5}
$$
Adding contradicts the supposition. This proves (1).

For the upper density, take the centers in any ball of radius $L+1$. The radius-$1.3$ union fits in the ball of radius $L+2.3$, while the number of these centers times $V$ bounds the occupied volume in the radius-$L$ ball. Let $L$ tend to infinity. For the variant with an exterior bound, apply (1) in expanding windows in a periodic packing. Cropped volumes have only boundary-order error, so the center density times the parenthesis in (1) is at most $1-p$. Use the [periodization and saturation reduction](../../flags/README.md#1-geometric-setup).

[li]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/paper.pdf
[data]: https://github.com/Felpix-Studios/sphere-packing/blob/7c17998e895690854512d486e44a824a00c4ee59/preprints/D5-D7/data/D5/D5_BONF_R8_5_2BLK.json
[d4]: https://hexagonmath.org/pdf/2612.02146v1
