# A uniform density theorem for approximate root configurations

The following extends the [contact propagation theorem](crystallization.md) to perturbations. No exact contacts, common choice of axes, prescribed lattice positions or bounded displacement from a single lattice are required.

Use minimum separation $\sqrt2$. Write $R$ for the roots, $\Lambda$ for their lattice and $P$ for its Voronoi cell. Say a site $p$ has error $e(p)$ equal to the minimum, truncated at one, of
$$
 \max_{r\in R}\|p_r-p-U r\|
$$
over orthogonal maps $U$ and distinct other packing sites $p_r$. Use one if there are too few sites. Compactness and local finiteness give attainment whenever the error is below one. For a fixed tolerance $\epsilon$ call a site good if $e(p)\le\epsilon$.

**Theorem.** For each row there exists a positive tolerance $\epsilon$ with the following property.

| Dimension | Roots | Bound $B$ | Sharp upper number density |
|---:|:---:|---:|---:|
| 5 | $D_5$ | 16 | $1/2$ |
| 6 | $E_6$ | 28 | $1/\sqrt3$ |
| 7 | $E_7$ | 46 | $1/\sqrt2$ |

Assume that

1. two distinct good sites have distance at most $3/2$, and
2. each site that is not good has at most $B$ other sites that are not good within distance $3/2$.

Then the upper number density is at most the table value. The root lattice attains it. Among periodic packings equality forces an isometric copy of that lattice. The tolerance is uniform over all sizes and periods. The proof gives existence without a numerical value.

No saturation or connectedness assumption is needed. There is also a one-site version. Assume just one good site in condition 1 and replace $B$ in condition 2 by $11,19,31$ respectively. This implies the two-site hypotheses for sufficiently small tolerance. Otherwise every selected neighbor of the good site would be bad and would have at least $12,20,32$ bad neighbors in its own shell graph within distance $\sqrt2+2\epsilon<3/2$.

## 1. Local limits and the propagation of good pairs

Consider any sequence with tolerances tending to zero. Translate an occupied site to zero, retaining the good and bad labels. A subsequence converges locally to a separated configuration with labels. This follows by the uniform packing bound on the number of sites in bounded regions and diagonal subsequence extraction. Every point in the limit is approached by a sequence with constant label. No point of bounded distance can disappear except by passing out of the region in question. One can use growing balls with no limit point on their boundary.

Every good limit site has the full root configuration. Two good limit sites within $3/2$ must actually touch. Indeed, relative to a site with all root contacts, any other site outside its root shell has distance at least $2/\sqrt G>3/2$ by inversion in the [root polar](root-cells.md), with $G=5/4,4/3,3/2$ respectively. Each bad limit site has at most $B$ bad contacts because $\sqrt2<3/2$. Some bad limit sites may also have the full root configuration. Thus the bound holds in particular for contacts between actual defects.

If the limit contains a pair of good sites within $3/2$, the [exact theorem](crystallization.md) applies. It places the limit on the lattice and its proof gives at least $|R|-1$ contacts at **every occupied site**. At a bad limit site at least $|R|-1-B$ contacts are good. They include two touching ones. Otherwise the contact directions would have pairwise nonpositive inner products, since root pairings are integral. Such a set has size at most $2n$. Indeed the Gram matrix of $m$ unit directions has sum of squares at least $m^2/n$, sum of entries nonnegative, and the sum of these two quantities is at most $2m$ by $t^2+t\le0$ on $[-1,0]$. Here $|R|-1-B>2n$. At a good site either a good neighbor already exists or we can use the preceding argument at a bad neighbor. Every site is therefore within $2\sqrt2$ of an endpoint of a good contact pair.

For a packing satisfying the hypotheses let $S$ be the nonempty set of endpoints of pairs of good sites within $3/2$. For all sufficiently small tolerances, **every point of space** is at distance less than six from $S$. To see this, if the conclusion fails along a sequence, continuity of distance from $S$ gives points at distance exactly six. Translate such a point to the origin and take a local limit, keeping a witnessing good pair at bounded distance. The preceding argument applies. The origin lies within $\sqrt G$ of a lattice position. If the position is vacant it has an occupied neighbor at distance $\sqrt2$. From any occupied site a good contact pair has an endpoint within $2\sqrt2$. Thus the limit has such an endpoint at distance at most
$$
 \sqrt G+3\sqrt2<6.
$$
This pair persists within $3/2$ in the approximating sequence, contradicting distance six. Here the local convergence argument works unchanged when based at arbitrary points of space.

Consequently **every pointed limit** is a subset of the lattice, with at most one prescribed neighbor missing at each occupied site. This assertion alone would give an asymptotic bound as $\epsilon\to0$. To obtain an exact inequality for a fixed positive tolerance we need a strict local estimate.

## 2. First-order cost of an imperfect star

Translate a site to zero and rotate to minimize its error. For sufficiently small error $e$, write the selected points as $r+h_r$, with $\max\|h_r\|=e$. There is a constant $a>0$ depending only on the row such that
$$
 \sum_{r\in R}\langle r,h_r\rangle\ge a e. \tag{1}
$$
If this fails for every such $a$, take a sequence of positive errors tending to zero and pass to limits $u_r=\lim h_r/e$ with the normalized sum nonpositive. By separation each $\langle r,u_r\rangle\ge0$, hence all are zero. For each touching pair $r,s$ we also have
$\langle r-s,u_r-u_s\rangle\ge0$.
The sum over unordered pairs is $(d/2)\sum_r\langle r,u_r\rangle=0$, since the $d$ neighbors of $r$ in the root graph sum to $dr/2$. Each pair equation is thus an equality.

The only solutions to these linear equations are $u_r=Lr$ with $L$ skew-symmetric. The [rank check](check_local_rank.py) represents roots by pairings with the simple roots and velocities by coefficients in the simple-root basis, giving an integer matrix. Reduction modulo the prime 1009 gives the following ranks, lower bounds over the reals.

| Dimension | Rows | Columns | Rank modulo 1009 | Nullity |
|---:|---:|---:|---:|---:|
| 5 | 280 | 200 | 190 | 10 |
| 6 | 792 | 432 | 417 | 15 |
| 7 | 2142 | 882 | 861 | 21 |

The rotations account for the full nullity since the roots span. Replacing the minimizing frame by $\exp(eL)$ in these coordinates leaves error $o(e)$, a contradiction. This proves (1).

## 3. Nearby stars control the other bisectors

For any site $p$ put $E(p)=\max_{\|q-p\|\le7}e(q)$, including $p$. We claim that as $E(p)\to0$, in the best frame at $p$ the relevant sites match the lattice with errors $O(E(p))$.

Write $E=E(p)$. Across a selected root step, the stars at both ends have frames agreeing as root sets up to $O(E)$. In detail, suppose the first frame agrees with $R$ up to $O(E)$, and the step is $r+O(E)$. The reverse step and the differences to the common neighbors give steps $-r+O(E)$ and $s-r+O(E)$ at the second site for $s,s-r\in R$. All are in its selected star. Otherwise the site would have an extra neighbor at distance tending to $\sqrt2$ besides an entire limiting root configuration. This is impossible by separation and the polar radius bound. Each of the corresponding vectors in the second exact frame is therefore within $O(E)$ of its ideal value. The finite reflection closure in the [second-shell proof](second-shell.md) generates the entire root set from these vectors. Each of those finitely many reflection formulas is Lipschitz on the bounded data, so the estimate passes to the whole frame.

Each lattice vector of length at most six is a sum of at most 18 roots with all partial sums of length at most six. Use a shortest sum, whose terms have nonnegative pairings, by the [root sum argument](root-cells.md). Following this bounded number of steps stays within seven for small $E$, and yields sites at every such lattice vector up to $O(E)$. The sites are distinct for distinct vectors. Any additional site within four would be within $\sqrt G$ of a lattice vector of length at most six by the lattice covering radius. It would have to coincide with the matched point there by separation, since $\sqrt G<\sqrt2$. This proves the claim. The same argument for zero error is exact.

## 4. Volume variation and summation

Let $V(p)$ be the volume of the site's Voronoi cell clipped to a ball of radius two about that site, and $V_0=\operatorname{vol}P$. For $E(p)$ tending to zero we have
$$
 V(p)=V_0+\frac{A}{2\sqrt2}\sum_r\langle r,h_r\rangle+o(E(p)), \tag{2}
$$
where $A>0$ is the common area of a root facet of $P$.

To justify differentiability, use the fixed finite list of nonzero lattice vectors of length at most six matched above. Only vectors of length below four can matter for this clipped cell. In unit direction $u$ the reciprocal radial extent is
$$
 \max\left(1/2,\ \max_y 2\langle y,u\rangle/\|y\|^2\right).
$$
It is uniformly Lipschitz in the list of displacement vectors $y$ near the lattice. At the lattice almost every direction has a unique active plane, belonging to a root. Indeed $P$ lies strictly inside the clipping sphere and the root inequalities alone define it. The ties between distinct planes have measure zero. Integration of the radial extent to power $n$ divided by $n$ thus gives a first derivative by dominated convergence, with a little-oh remainder uniform over perturbation directions by compactness of the unit sphere of the finite list space. On the facet of $r$ the plane's outward normal speed at $x$ is $\langle r-x,h_r\rangle/\sqrt2$. Integrating that speed gives the derivative of volume, equivalently by the cone formula $du=(u\cdot\nu)dA(x)/\|x\|^{n-1}$ for unit normal $\nu$ and $u=x/\|x\|$. The facet is centrally symmetric about $r/2$ by the lattice isometry $x\mapsto r-x$ interchanging its two cells. This gives (2).

Now choose $c>0$ smaller than $aA/(2\sqrt2)$ and smaller than the volume gained by deleting any one root neighbor from the otherwise full lattice, measured in the clipped central cell. Each such gain is positive because at $r/2$ the only tie with the origin is $r$, and that point is inside the clipping sphere.

For any $\eta>0$, all sufficiently small tolerances in the theorem give at every site
$$
 V(p)\ge V_0+c\,e(p)-\eta E(p). \tag{3}
$$
Otherwise take a contradicting pointed sequence. The clipped volume converges by the radial formula, and the limit from §1 is a subset of the lattice. If a root neighbor is absent the strict volume gain suffices since $e(p)\le1$. If all are present, $e(p)\to0$. When $E(p)$ stays bounded away from zero the negative term gives strict slack in the limit. In the remaining subsequence $E(p)\to0$, so (1) and (2) give (3), including the exact case $E=0$.

By disjoint balls the number of sites within seven of any site is bounded by a dimension-dependent constant $M$, for instance $(1+7\sqrt2)^n$. Choose $\eta=c/(2M)$. Sum (3) over a ball of radius $L$. Each error occurs at most $M$ times when replacing the maxima by sums. The outside sites within seven of the boundary cost $O(L^{n-1})$. The disjoint clipped cells lie in the ball of radius $L+2$. Therefore, with $N_L$ the number of centers counted,
$$
 N_L V_0+\frac c2\sum_{\|p\|\le L}e(p)
 \le \operatorname{vol} B_{L+2}+O(L^{n-1}).
$$
This proves the theorem uniformly in the center of the counting ball. In periodic equality all errors vanish, hence every site has an exact root shell. Propagation and the covering radius then force precisely the lattice.

The new finite check is **python geometry/check_local_rank.py**. See its [output](local-rank.log) and the [boundary check](check_boundary.py) used in §1.
