# A local geometric criterion for continuous shifts

Use common-frame complete $D_7$ layers in nine dimensions at separation $\sqrt2$. For a pair of sites let $X$ be the squared planar distance. Write $S,Q,m$ for the sum, sum of squares and maximum of the seven absolute coordinate rounding errors of the shift difference. Use
$$
 h=1-(Q-2m)_+.
$$
This continuous function of the shifts modulo $\mathbb Z^7$ belongs to $[1/4,1]$ and is a lower bound on $X$. Indeed squared internal distance is at most $1+Q-2m$, and $Q\le mS$ gives $h\ge1-(S-2)_+/2$.

**Theorem.** There is an absolute $\epsilon_0>0$ with the following property. Take $0<\epsilon\le\epsilon_0$. On pairs with $X<2$ choose types from the following table.

| Type | Requirement |
|---|---|
| I | $S\le\epsilon$ |
| O | $S\le3/2+\epsilon$ and $X\ge5/4-\epsilon$, with $S\ge311/250-\epsilon$ if $X\le36/25$ |
| N | No individual requirement |

Types I and O are called selected. Impose just two triangle rules, on triples having all three squared gaps strictly below two.

1. With an I edge, the other two edges agree on whether they are selected.
2. With three N edges, the sum of the three $h$ values is at least $5/2-\epsilon$.

Then the upper number density is at most one. The choices need only exist for each finite restriction. An N pair is allowed even if its shifts are nearly equal. No absolute origin for the shifts is used.

### Sufficient conditions without graph choices

For instance on projected pairs $X<2$ use I for $S\le\epsilon$, O for $\epsilon<S\le3/2+\epsilon$ and N for larger $S$. To verify the O conditions, a sufficient test is that the nearest rounding can have even sum, or more generally that the actual squared internal distance is at most $Q+\epsilon/2$. Then $Q\le S/2\le3/4+\epsilon/2$ and the small-$S$ bound in [the exact theorem](README.md) applies with its strict margin. For the two triangle rules the following simple sufficient conditions work together.

* All N pairs have $S\ge 2-\epsilon/2$.
* $\epsilon$ is sufficiently small.

Indeed two short-shift-linked sites have rounding sums to any third site differing by at most $\epsilon$. Also on an all-N triple $\sum S\le7$, giving $\sum(S-2)_+\le 1+3\epsilon/2$. The full criterion allows intermediate $S$ whenever the two local rules hold.

These sufficient conditions include a uniform open neighborhood of any configuration satisfying the corresponding even-rounding criterion and the gap $S\notin(3/2,2)$ on all pairs, with shifts perturbed independently and with separation preserved. For clarity, if the sup norm of each perturbation is at most $\eta$, every $S$ changes by at most $14\eta$, and both $Q$ and the squared distance to $D_7$ change by $O(\eta)$ uniformly on the compact shift torus. Choose $\eta$ sufficiently small compared with a fixed admissible $\epsilon$. This includes the half-grid but also continuous families such as the thirds example in [the exact theorem](README.md). The sharp example remains [the four-class packing](../../../local/d7-four-shift-fibers.md).

## Proof strategy

Use the assignment and all constants of [the binary theorem](../hybrid/binary/README.md) with the selected edges from the table. Short means type I and $X<T=5/4$. The other selected directions with $X\le C=36/25$ are ordinary compact. The term *mixed* here means the short edge has type I and both edges to the apex have type O. Use the same critical box $X\le1.02$, $Y,c\le1.28$. A negative triple has three N edges.

We justify the signed angular inequality (3) and limiting-star conclusion of [the perturbation ledger](../../a53/binary/ledger.md). The new points are the continuous triangle estimates, the absence of globally defined labels and the local cutoff $X<2$. The final compensation argument uses [the continuous contact lemma](contact.md). All compactness arguments below pass along sequences $\epsilon\to0$, fixing the finitely many local combinatorial choices and taking limits of the positions and the shifts modulo $D_7$. This is possible in every fixed-radius disk by the minimum projected gap $1/2$. All actual assignments and decisions are made at finite stages, including for gaps tending to $\sqrt2$.

## Local estimates for selected edges

An I pair has either equal or opposite parity after rounding its small displacement. For opposite parity the lower bound is $1+2m-Q\ge1+m$ for small $\epsilon$. Equal parity gives $2-Q$. Thus compact I pairs have opposite parity. On any fixed set of points whose shifts agree modulo $\mathbb Z^7$ in the limit, use a common nearby origin and local integer representatives for these parity comparisons. This is possible by convergence and needs no global choice. Two selected neighbors at any site have mutual square at least $1/2-\epsilon$ since their mutual $S$ is at most $3+2\epsilon$. Hence compact feet are strictly active for small errors.

At an interior corner involving a short side $ps$, all three pairs are strictly below the projected cutoff. The other two edges are selected by rule 1. If both are O, the mixed estimates of the perturbation ledger apply. Their squared lengths are at least $T-\epsilon$, and at most two. The fourth-competitor argument on the boxes requiring grouping or transfer is unchanged. Indeed the circumradius there stays strictly below $R=1/\sqrt2$. A competitor selected from $p$ or $s$ is selected from both. Neither comparison can be I, since the parity at one of $p,s$ would match in the limit. So both comparisons have limiting square at least $T$. A competitor selected only from the apex cannot be linked by I there, by rule 1. All other comparisons used in the fourth-competitor proof have limiting square at least $1/2$ by the selected-neighbor bound.

If one of the two remaining edges is I, all three shifts approach a common class. The limiting triangle must have squares $1,1,2$. Indeed some two parities agree, forcing a diameter of the limiting circumcircle, and the two remaining squares are each at least one. They must both be one by Pythagoras and the radius bound. The two near-unit edges are I by the O lower bound. If their squares are $1+a,1+b$ and the third is $2-d$, then $a,b\ge0$ and $0<d\le7(a+b)^2$ by the parity estimates above. This is exactly the hypothesis of [the two single-label corner estimates](../../a53/binary/ledger.md#interior-corners-of-a-single-binary-label). The diagonal itself may be O or I.

All other charge and transfer inequalities for selected neighbors persist by the same strict estimates as in that ledger. In particular at the apex of a critical mixed triangle both ordinary directions are compact, and every transferred amount has a unique recipient. The possible discontinuity of type O versus I on a long diagonal plays no role in the single-label estimates.

## Multiplicity

Use the two kinds of support in [the continuous angular proof](proof.md). The geometric bounds on their radii, angles and projections hold by the same argument as in the perturbation ledger. At a hypothetical triple of retained sites, all three gaps are strictly below the cutoff and all three are N. Rule 2 gives the closed limit bounds $1/2\le a,b,c\le1$ and $a+b+c\ge5/2$. A first-kind companion is linked by I, so all comparisons across different members of the triple or their companions have at least the same limiting $h$ as for the original pair by continuity. The companions are distinct from the original sites by selection and from one another by rule 1. Thus the first-kind exclusions of [the certificate](certificate.py) apply.

For a second-kind support name the apex $p$, its two companions $s,t$ and the other original sites $q,r$. Neither of the latter is a companion because $p$ is selected with both companions. Comparisons from $q$ or $r$ to $s,t$ are handled as follows.

* An I comparison is impossible by rule 1 applied with $p$. If $q$ has one O comparison, its other comparison is O or has square at least two by rule 1 with $st$. Hence both limiting squares are at least $T$, and the four-site test in `apex` excludes this case. Likewise for $r$. The same test applies if either site has both comparisons of square at least two.
* Otherwise for each of $q,r$ the set of companions with which it has an N edge is nonempty. If these sets meet, use their common companion in the all-N triangle with $q,r$. The two incident limiting $h$ values sum to at least $3/2$. They are also lower bounds at the other companion since its shift differs by I. Thus the five-site test in `apex` applies.
* The remaining case, after relabeling, has $|q-s|^2,|r-t|^2\ge2$. Put the common covered point at zero. From $|q|\le R$ and $|s|\le0.715$ we get $|q|^2+|s|^2\ge1$ and $|q+s|<0.15$. Using $D\le |t|\le0.715$,
$$
 |q-t|^2=2|t|^2+|q|^2+|s|^2-2t\cdot(q+s)-|s-t|^2
 \ge 2D^2+1-2(0.715)(0.15)-1.02>0.48.
$$
The same holds for $|r-s|^2$. Both $|q|,|r|$ exceed $D$ by the distant comparisons, so upper-radius substitutions for the two bounds $0.48$ are valid. The five-point cyclic test with these bounds and $a+b\ge3/2$ is [crossover.py](crossover.py), using eight subintervals just as in `apex`. Run `venv/bin/python -B sprint/a46/continuous/crossover.py` from repository root.

This proves multiplicity at most two. In particular no extension of the hypotheses to gaps at or above the cutoff is needed.

## Negative blocks and signed area

All strict negative-block comparisons of [the continuous proof](proof.md) apply on their closed limiting boxes. We check the inputs because the edge types are now local. Take a block at $p$ with endpoints $q,r$ and incident $h$ values $a,b$. Use $s$ for a third potential block endpoint or compact direction. In taking the limit use the following lower bounds on squared gaps from $s$ to $q,r$.

* On a pair with square at least two use $T$.
* On an O pair use $T$, on an I pair use one, and on an N pair use its limiting $h$.

There are two exceptions to this convention. For an I link $ps$ simply use $a,b$ by continuity, as in the two same-class tests. For an O link $ps$ and an N pair $qs$, the sum of the two limiting bounds on $pq,qs$ is at least $L=561/500$. This is an additional inequality, since $S_{ps}\ge311/250-\epsilon$ and $S_{pq}+S_{qs}\le7-S_{ps}$ as in [the exact criterion](README.md). Likewise at $r$.

If $ps$ is N and $qs$ is N, the triple $p,q,s$ is negative. Rule 2 gives the lower bound $3/2$ on the sum of the limiting $h$ on $pq,qs$. If $qs,rs$ are both N, the same observation on $q,r,s$ gives the lower bound $3/2$ there. With either comparison selected or distant its individual lower bound is at least one, so the general block test applies whenever both bounds are at least $1/2$. In the weak case, say the limiting bound on $rs$ is below $1/2$, this comparison is N. The pairs $ps$ and $qs$ cannot be N by their respective triangles with $rs$. In the case $ps$ is O, $qs$ cannot be I by rule 1 with $p$. Thus the weak test has all the required inputs. The case $ps$ is I was already covered by the same-class tests.

Consequently the empty-block tests, endpoint distances, group exclusions and exceptional charge estimates persist. In particular two distinct candidate endpoints are separated by a limiting squared gap at least $1/2$ by rule 2 or their other gap bounds. Exceptional bearings with type I at $p$ have mutual limiting square at least two by their parities. The threshold $0.7$ for the extra $0.1$ allowance is applied to the actual minimum of $a,b$. For limits approached from below at equality, the spending test still uses this allowance in the box covering $0.7$ from below. The threshold $1.38$ on the exceptional type I direction needs no change.

The negative cost integral now uses lower cutoff $(5/2-\epsilon)/9$ by rule 2 and the centroid identity. For penetration from an I short reservation replace $a$ by $a-\eta(\epsilon)$ and similarly for $b$, where $\eta(\epsilon)\to0$ bounds the change of $h$ on moving a shift by at most $\epsilon$ modulo the integer lattice. This exists by uniform continuity. The remaining width and this upper cost are continuous in the parameters with the discrete flags held fixed, as in [the perturbation ledger](../../a53/binary/ledger.md). Thus by compactness each actual negative block leaves a uniform positive residual for sufficiently small $\epsilon$.

Let $\mathcal T$ be the critical mixed triangles, $A_p^{\rm ret}$ the assigned sets, $\beta=D^2-1/\pi$ and $d_U$ the area of a triangle $U$ minus $1/2$. The same accounting as in (3) of the perturbation ledger gives
$$
 \sum_{p\in F}|A_p^{\rm ret}|
 \ge |F|+\frac{\beta}{2}\sum_{p\in F}e_p^0+\sum_{U\in\mathcal T}d_U ,
$$
where $e_p^0\ge0$ is the angular slack with critical group surpluses omitted. Indeed only the area comparison in a critical triangle can fail. Every other strict comparison persists, the circle endpoint estimates for short sides use $X\ge1$ exactly, and the single-label interior corners were handled above.

## Vanishing slack forces relative half-grid positions

Suppose along a sequence $\epsilon\to0$ a site's $e_p^0$ and all its incident $d_U^+=\max(d_U,0)$ tend to zero. The [limiting-star conclusion](../../a53/binary/ledger.md#limits-of-stars-with-small-slack) holds with the same proof. Negative blocks, noncritical groups and the strictly slack mixed or ordinary corners disappear. A long direction surviving between short directions approaches the diameter cutoff, with angular image tending to zero. Circle endpoints with nonvanishing angle tend to the unit short half-sides of angle $\pi/4$. The remaining sectors are right-angle square corners or critical mixed corners with squared sides tending to $1,5/4,5/4$. These full sectors exhaust the assigned region up to vanishing area.

In each limiting square sector the participating shifts agree modulo $\mathbb Z^7$. At a critical mixed tile the short base endpoints have shifts differing by an odd integer vector in the limit. The two comparisons from the apex to them thus have internal squared distances $Q$ and $Q+1-2m$ in some order, using the limiting common rounding data. Both must be at least $3/4$ by separation. The O condition gives $S\le3/2$ in the limit, so
$$
 3/4\le Q\le S/2\le3/4.
$$
Every coordinate rounding error therefore vanishes or is exactly $1/2$, with precisely three halves. This is the requisite half-grid structure **within** the limiting tile.

If all stars in the neighborhood have this limiting description, the square sectors complete to squares. A unit short edge survives at both endpoints as the same compact I edge. Either side supporting a critical group at one endpoint supports the very same group at the other by the grouping rule. Thus the side incident to a square sector must be square at the other endpoint too. The perpendicular unit directions give the fourth vertex, with the same limiting shift modulo $\mathbb Z^7$.

## Compensation of critical losses

Use the nonnegative measure $\nu$ of [the localized pairing proof](../../a53/binary/README.md), consisting of the multiplicity deficit on the union of the $R$-disks, the atoms $\beta e_p^0/2$ at the sites and the atoms $d_U^+$ at critical circumcenters. We obtain the same estimate, for every fixed $\alpha>0$ and sufficiently small $\epsilon$,
$$
 d_U^-=\max(-d_U,0)\le\alpha\,\nu(B(o_U,5)).
$$
Suppose otherwise along a sequence. The losing triangle tends to squared sides $1,5/4,5/4$ by strict monotonicity of area on the limiting critical box. Its loss and the measure of the indicated ball tend to zero. Normalize the triangle horizontally as in [the continuous contact lemma](contact.md). All sites within distance three of the circumcenter have $e_p^0\to0$ and all their incident $d_V^+\to0$, since their triangles have circumradii below $R$. These sites suffice to complete all squares of the sites within distance one, by the preceding argument.

The same double-coverage argument as in the localized pairing proof gives a second tile covering the limiting circumcenter $O$. Indeed on the disk of radius $1/20$ about $o_U$ the multiplicity deficit tends to zero in integral. Every contributing site is within distance one and its area outside the full sectors tends to zero. Take doubly covered points off ties tending to $O$ and pass to a subsequence fixing a covering site $q$ other than the original three, and its sector. The original three are pairwise selected. The limiting site $q$ is within $R$ of $O$. By the first part of the continuous contact lemma, its limiting squared shift bound against $p,s$ is $1/4+u$ with $u<1/4$. Hence its rounding sum to them exceeds three. Its rounding sum to $t$ exceeds $3/2$ by the triangle inequality. Every vertex of its own tile has rounding sum at most $3/2$ to $q$, so the two tiles have disjoint vertices.

The contact lemma now gives a second mixed tile with the asserted complementary positions and shifts. It is the limit of actual critical triangles $V$, since square sectors have been excluded. The six limiting shifts therefore lie on a single translate of the half-grid. The shifts at the finite stages differ from those six limiting representatives by errors tending to zero, after coherent choices modulo $D_7$. Thus the [paired triangle comparison](../../a53/binary/pair.md) applies directly to the six points, without any assumption on the other shifts. The second circumcenter lies in $B(o_U,5)$, giving $d_V^+\le\nu(B(o_U,5))<d_U^-/\alpha$, the desired contradiction.

Finally the disks $B(o_U,5)$ have bounded multiplicity, at most $31^6$ by the same packing count. Sum with $\alpha=1/(2\cdot31^6)$ and combine with the signed area inequality to get
$$
 |F|\le2\,\mathrm{area}\!\left(\bigcup_{p\in F}B(p,R)\right).
$$
The [window argument](../../a01/README.md) proves the stated density result.
