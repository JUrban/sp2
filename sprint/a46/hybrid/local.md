# A local half-grid tolerance for D7 layers

**Theorem.** There is an absolute $\delta>0$ with the following property at minimum separation $\sqrt2$ in nine dimensions. Let complete $D_7$ layers lie over the plane. For every projected pair $p,q$ at distance **strictly below** $\sqrt2$, require a common translation lattice and
$$
 \operatorname{dist}_\infty(t_q-t_p,\tfrac12\mathbb Z^7)\le\delta
$$
in its coordinates, where $t_p,t_q$ are the shifts. Then the upper number density is at most one. This is sharp by [the four-class example](../../../local/d7-four-shift-fibers.md).

The shifts need not approach a single translate of the half-grid uniformly across the entire configuration. We use the local estimates of [the perturbation proof](../../a53/binary/README.md). The argument below explains why those estimates on bounded sets suffice without incurring a boundary loss.

## Labels in bounded disks

Fix a finite set $F$ of projected sites. Join pairs of distance strictly below $\sqrt2$. Within each connected component the translation lattice is fixed. Choose one coordinate frame for it. Any other such frame differs by signed permutation, because the shortest nonzero dual vectors are exactly $\pm e_i$ (the dual is the union of the integers and the all-halves coset). Signed permutations preserve the half-grid condition and all the label comparisons. Components can be treated separately since the open radius-$R$ disks, $R=1/\sqrt2$, of different components are disjoint.

For each oriented edge let $b_{pq}\in\tfrac12\mathbb Z^7$ be the nearest half-grid vector to $t_q-t_p$, and put $w_{pq}=t_q-t_p-b_{pq}$. These are unambiguous in fixed representatives if $\delta<1/4$. Changing shift representatives changes $b_{pq}$ only by $D_7$. On edges the Hamming distance is the number of nonintegral coordinates of $b_{pq}$. In the integral case the parity relation is the sum of its coordinates modulo two. In particular selection, short and ordinary directions and any equal-label parity tests on edges have intrinsic meanings.

Consider any disk of radius ten and all the sites of the component in that disk. They number at most $M=41^2$. Indeed the $D_7$ covering radius $\sqrt{7/4}$ gives minimum projected separation $1/2$, so use disjoint disks of radius $1/4$. For the covering bound, round coordinates to nearest integers, correcting parity if necessary at one coordinate of largest error $s$. The squared distance is at most $7s^2+1-2s\le7/4$ on $[0,1/2]$.

In each component of the graph **induced on the disk**, choose one root and subtract its internal shift from every site of that induced component. These translations are independent. Distinct induced components have pairwise projected distances at least $\sqrt2$, so the translated configuration in the disk still gives a packing with exactly the same projected positions.

Along any simple path from a root, summing the edge decompositions shows that each translated shift is within $M\delta$ in sup norm of the half-grid. This works even if the original component splits in the disk or a path outside the disk gives very different accumulated errors. Choose $M\delta<1/8$. The nearest half-grid representatives of any two adjacent translated shifts differ by exactly $b_{pq}$, since their errors differ by less than $1/4$ per coordinate. Hence all intrinsic edge tests agree with the ordinary common-origin label tests in the translated disk. No path-independence condition on large cycles is needed.

## Local dependence of the accounting

Use [the perturbed angular assignment and charges](../../a53/binary/ledger.md). Here a negative triple has all three Hamming distances at least four. The following observations give a common definition on the whole component using only the intrinsic edge tests.

* Bisectors cutting an open radius-$R$ disk come from edges. At radius at most $D=3/5$, two sites closer than the center are within $2D<\sqrt2$ of the center and of each other. The extra negative-triple exclusion therefore needs only edges. The same holds for any angular block eligible for a loss. Its two bearing sites have overlapping open shadows at radius $D$, putting their mutual gap strictly below $2D$.
* An interior corner of a retained bisector region lies on a circle of radius less than $R$ through the three contributing sites, so every pair is an edge. A grouped triangle or a transfer concerns exactly such a corner. The fourth-competitor exclusion, when needed, considers only other sites in its closed circumdisk. The flags of all critical groups, the modified charges, and the per-site noncritical slack $e_p^0$ of the perturbation proof can thus be calculated from the full star of $p$ and the induced edge tests. In particular a received transfer at $p$ is determined by the two incident neighbors of that corner. For the negative charge use the geometric integral from [the area proof](binary/area.md), with the same uniform lower cutoff in all stars as in the perturbation proof.
* All tests at one site can be made in its radius-ten translated disk. In particular the auxiliary comparisons involving an unjoined pair of neighbors in an angular argument are valid in that disk, even when the words used to derive them would differ under a different choice of roots. Such comparisons prove bounds and do not enter the definitions of charges. Multiplicity at a point $z$ is determined by sites within $R$ and their stars. It too is bounded by the translated disk centered at $z$.

Choose $\delta$ so that $M\delta$ is below the uniform tolerance for the angular estimates. Summing those estimates on the actual finite set now gives exactly the signed inequality (3) of [the angular audit](../../a53/binary/ledger.md). Indeed the underlying pieces and charges are the same in every disk containing the required stars. Transfers cancel at the two ends of the same edge, and each grouped triangle has the same status from all three vertices. This uses the local charge proof, without summing density bounds for overlapping disks.

## Localizing a critical loss

Use $d_U^\pm=\max(\pm([U]-1/2),0)$ for each critical triangle $U$ of area $[U]$ and circumcenter $o_U$. As in [the perturbation proof](../../a53/binary/README.md), let $\nu$ consist of the multiplicity deficit $2-m$ on the union of the radius-$R$ disks, atoms $\beta e_p^0/2$ at the sites, and atoms $d_U^+$ at the critical circumcenters, with $\beta=D^2-1/\pi$. Then
$$
 2\left|\bigcup_{p\in F}B(p,R)\right|
 \ge |F|+\nu(\mathbb R^2)-\sum_U d_U^-.
$$
Here work in one component at a time.

For a fixed $U$, compute the assignment instead on the translated disk of radius ten about $o_U$. The resulting measure agrees with $\nu$ on $B(o_U,5)$. For the density on this ball only centers within $5+R$ matter. For its critical-group atoms all three sites are also within $5+R$. Their stars, including even the stars of immediate neighbors, lie strictly inside the translated disk since $5+R+2\sqrt2<10$. The same observation applies to site atoms. Thus the original $U$ occurs with the same loss. Applying [inequality (5)](../../a53/binary/README.md) directly in this translated disk gives
$$
 d_U^-\le a\,\nu(B(o_U,5))
$$
for any fixed $a>0$ on taking $M\delta$ sufficiently small. Use the same numerical tolerance $M\delta$ in the definitions of both measures so that any uniform error allowances in the angular estimates agree. The radius-five disks have multiplicity at most $N=31^6$ by the packing count there. Taking $a=1/(2N)$ and summing proves the sharp finite assertion. Summing over the original components and using the enlarged-square and cube counts gives the theorem.

## The threshold at projected gap $\sqrt2$

The graph is formed separately for each actual configuration. At exact equality the bisector is tangent to the radius-$R$ disk, changes area only on a null set and cannot be an active straight side of positive length. An exact-threshold pair also cannot participate in any of the strict interior tests just listed. If it lies across distinct induced components, independently translating their shifts preserves the full separation inequality even at equality.

In a limiting argument one first translates each finite disk as above, **before taking limits**. The common-origin proof can then be applied to that whole disk. In particular every pair has the closed projected lower bounds from its translated labels up to the stated uniform tolerance. A sequence of gaps tending to $\sqrt2$ from below can retain its edge records on a subsequence. Its bisector chord has length tending to zero, but near-right corners with a long direction are still accounted for at the finite stages by [the single-label corner estimates](../../a53/binary/ledger.md). For gaps tending to $\sqrt2$ from above, translated labels can be arbitrary across the two components. Every binary lower bound is at most two in square, so the limiting inequality holds for all those labels. No graph or charge is recomputed by declaring a limiting pair to be an edge. In particular no labels chosen in disjoint disks need to coincide at a newly limiting contact.

To see the distinction from a global shift condition, take projected sites $(n\sqrt{1+2\eta},0)$, $n\in\mathbb Z$, with internal shifts $n(e_1+\eta e_2)$ for $0<\eta<\delta$ irrational. Only consecutive pairs are edges. Their projected and internal squares sum to $1+2\eta+(1-\eta)^2=2+\eta^2$. Thus the layers fit, each edge passes the local test, and the shifts modulo the half-grid are dense along the second coordinate. The local hypothesis allows drift beyond any small fixed common-origin tolerance.
