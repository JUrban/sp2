# Explicit local tolerance with variable orientations

**Theorem.** In $\mathbb R^2\times\mathbb R^7$ take full layers $\{p\}\times(x_p+U_pD_7)$ at minimum separation $\sqrt2$, with arbitrary orthogonal $U_p$. Fix $G=\tfrac12\mathbb Z^7$ in orthonormal coordinates. Test a pair only when

1. its projected length is at most $6/5$, and
2. it belongs to a triple contained in some open disk of radius $R=1/\sqrt2$.

For each tested pair require every difference of internal centers between the two layers to be within Euclidean distance $e=10^{-26}$ of $G$. Then the finite estimate and the quantitative stability bound [(E)](effective.md) hold with the assignment specified below, and upper number density is at most one. For $U_p=I$ throughout, $e=10^{-14}$ suffices. The [four-class construction](../../local/d7-four-shift-fibers.md) attains density one.

This strengthens the hypothesis range and makes the tolerance effective in [the variable-frame theorem](../lead/layers/full.md). In addition to [its four-label reduction](../lead/layers/rotation.md), we use [the enlarged angular tests](effective.md), [connectivity of triple supports](local.md), [the explicit paired estimate](six.md) and [the quantitative companion argument](companion.md). We give all changes needed to those proofs. A direct angle inequality simplifies the [all-integral corner argument](../a53/binary/ledger.md#interior-corners-of-a-single-binary-label).

## 1. Local data and assignment

Call the pairs in condition 2 relevant and the tested pairs links. All sites have projected separation at least $1/2$ by rounding against one layer in its own frame. For every site incident to a link, $U_pD_7\subset G$. Indeed all multiples of each such translation vector are within $2e$ of $G$ by subtraction, whereas a nonzero residue in any coordinate has a multiple at distance at least $1/8$ from the half-steps. The hypothesis on links is therefore equivalent to this lattice membership at incident sites and $\operatorname{dist}(x_p-x_q,G)\le e$ on links.

On the finite set under consideration make a graph joining the relevant pairs connected by at most eight links. This includes every link. Use relative labels and errors along this graph as in [the local lifting argument](local.md#local-labels), using the nearest grid difference along each graph edge, of error at most $8e$. Thus each connected comparison on at most 100 vertices has common representatives within $800e$ of their actual shifts after subtraction of a common origin, and their edge differences agree with the graph labels. The rounded layers live in $G$. Sites isolated in this graph use no labels.

Use the cube classes, two parities and completed distances $K$ on the rounded layers as in [rotation.md](../lead/layers/rotation.md). Translation of the whole chart does not affect the data. A set of at most four classes can be realized by binary words with these Hamming distances. At positive $K$ the squared projected distance is at least $2-K/4-z_0$, with $z_0=10^{-10}$. Indeed the rounded internal minimum is at most $\sqrt{K/4}$, and the actual minimum differs by at most $1600e$. At equal class the usual integer estimates apply in its own frame. All numerical label comparisons in [robust.py](robust.py) are therefore available. They need at most four classes at a time by the four-label reduction. In particular a first-kind companion adds no class, and the second-kind angular exclusion uses just the one supported apex, its two same-class companions and two further original sites.

Use [the binary assignment](../a46/hybrid/binary/README.md) with the perturbed short and mixed definitions of [the near-grid proof](../lead/layers/tolerance.md), **making all selected cuts on graph edges**, including the like-parity diagonals. There are no final deletions. Ignore nongraph pairs. Test the inner rule only on graph triangles. A site with no incident graph edge keeps its radius-$D$ disk. The critical triangles are grouped as before. Use the matching, $\mathcal L$, $e_p^0$, $t$ and $n_0$ of [the effective theorem](effective.md), replacing words by classes, and complements by the unique opposite cube class. The six matched vertices must be connected by links within their union.

## 2. Multiplicity needs only the tested pairs

Suppose three sites retain an off-boundary point $z$. Their pairs are all relevant. If the three radii are at most $D$, all three pairs are links and the original inner rule suffices. Otherwise add the one or two companions for each of the retained sites of radius above $D$, giving the set $H$ of [the connectivity proof](local.md#why-the-multiplicity-proof-remains-local). Each companion edge from a supported site is a link since it is a graph edge of length less than $6/5$. All radial and right-angle support estimates are unchanged.

We verify that the three entries of the angular table in that proof still hold between different link components of $H$, even though a pair of distance at most $1.2$ need not be relevant a priori. Suppose $H$ is disconnected. Every component contains an original site. Each original is farther than $1.2$ from originals of other components by relevance, hence has radius greater than $.45$. Each companion has radius at least the radius of its own site by the cut, so all radii lie in $[.45,.75]$.

**Relevance observation.** For a supported site at radius $d$, put $a=R-d$, so $0<a<.108$. Its companion radii are at most $R+a/3$. For the first kind this follows from
$$
 d^2+T(1-\sqrt2d)=R^2+Ra/2+a^2\le(R+a/3)^2
$$
since $a\le3R/16$. For the second kind $d\le.633$ and the companions have radius at most $.715$.

Consider a pair in different components including at least one companion, at angular distance at most $125^\circ$. Choose a supported parent of a companion in the pair, maximizing $a$ if both are companions. This parent is a third site, being in the same component as its companion. Move the test center from $z$ by distance $a$ along the angular bisector of the pair. Both radii before the move are at most $R+a/3$. At the new center both distances are strictly below $R$. Indeed the squared distance at original radius $r$ is bounded above by
$$
 r^2+a^2-2ra\cos(62.5^\circ).
$$
This is below $R^2$ at $r=0$ and at $r=R+a/3$, using $2R/3+10a/9<2R\cos(62.5^\circ)$, hence throughout by convexity. The chosen parent is at distance at most $d+a=R$. Shortening the move by a sufficiently small positive amount makes all three inequalities strict. Thus this pair is relevant as well.

It follows that any pair between components with angular distance at most $125^\circ$ has distance greater than $1.2$. Pairs with larger angular distance already meet the required angle bounds. This proves the same table as in [local.md](local.md), including the $38^\circ$ bound on arbitrary pairs from projected separation. The cyclic run argument there proves connectivity unchanged. In its shared-companion case the supported original pair is relevant and joined by two links, so the selected graph cut applies. Now all three original pairs are graph edges since $|H|\le9$. Multiplicity at most two follows by the checked negative-triple exclusion.

## 3. Accounting with all diagonal cuts

All uses of a graph edge in a negative block are justified because even the strict eligibility test gives a common point of the radius-$D$ disks, so all three pairs are links. In particular the fourth-label and endpoint tests use only the labels in the chart of the central star. At any interior mixed meeting there is a common open $R$-disk. For regrouping or transfer there are two incident links in that triangle, giving all three graph edges. A possible fourth competitor has a graph edge to at least one of its vertices. The fourth-competitor argument uses local **label** comparisons $K\le3$ for the other vertices, regardless of which graph edges are present. All the strict checks of [§1 of the effective proof](effective.md#1-angular-checks) apply.

Here is the sole new interior corner case. Suppose a short side at $p$ meets a diagonal cut to $t'$ of the same class and parity as $p$, with $s$ the short neighbor. Write
$$
 |ps|^2=1+a,\quad |st'|^2=1+b,\quad |pt'|^2=2-c,
 \qquad c>0.
$$
The chart on the two cuts gives $a,b\ge0$, $c\le d^2$ for the norm $d\le8e$ of the shift-error difference on $pt'$, and $d\le\sqrt7(a+b)$ by the two opposite-parity comparisons. With the common squared radius $r$, the chord argument of [§2](effective.md#2-short-sides-diagonal-deletions-and-the-total-estimate) at $s$ gives $a+b\le2d$ and $1/2-r\le d^2/4$. The angle $\theta$ at $p$ is acute, and the sine rule gives
$$
 \theta=\arcsin\sqrt{(1+b)/(4r)}
 \ge\arcsin\sqrt{(1+b)/2}\ge\pi/4+b/2 .
$$
At the short side the estimate in that section gives
$$
 A(1+a,r)\le\pi/4-2a+10d^2/4.
$$
Reserve this positive short charge and nothing at the diagonal. The spare width is at least $.4(a+b)$ since $d^2\le8e\sqrt7(a+b)$. This uses the angle between the normals and works even if the diagonal foot is outside the active side. Any other same-class cut meeting a short one has parity opposite to the center, so the estimate on two short sides in that section applies as written.

The new margin suffices to reserve the same $\lambda=10^{-14}$ per unit of short-edge excess on edges outside critical groups while keeping $h_p=\beta e_p^0/4$. With no deletion cost, the total inequality becomes
$$
 \sum_p |V_p^*|-|F|\ge\lambda\mathcal L+\sum_p h_p+\sum_{J\in\mathcal T} d_J,
 \qquad d_J=[J]-1/2-\lambda(X_J-1).
$$
For an arbitrary critical triangle the squared legs are at least $T-2e$ since their graph edges are links and $K=3$. For the common standard frame use $T-e^2$ by the rounding estimate. Thus (1) of the effective proof holds with the last term replaced by $-\tau$, where $\tau=e$ in variable frames and $\tau=e^2$ in the common standard frame. This uses $2(.21)(2e)<e$.

## 4. Explicit pairing in two frames

Keep the threshold $10^{-4}$ of [the six-site estimate](six.md). Write $A,B,C,E,F,G$ for the sites and also for their rounded classes. For an eligible pair of critical triangles,
$$
 A=B,\qquad E=A^*,\qquad F=G=C^*,\qquad K(A,C)=3
$$
and each base has opposite layer parities. The argument of [the variable-frame theorem](../lead/layers/full.md#paired-triangles-in-two-frames) gives the needed three- and four-coordinate comparisons directly at this threshold. For clarity, changing the planar squared lengths of $AC,BC,EC$ from the reference values costs at most $5t$ each. The shift errors change each internal minimum by at most $2t$, hence its square by at most $6t$ using the rounded upper bound $\sqrt{7/4}$. Thus the rounded minimum squares for $AC,BC,EC$ are at least $3/4-11t,3/4-11t,1-11t$, respectively. They are multiples of $1/4$ on the grid, so the exact lower bounds $3/4,3/4,1$ hold.

In the frame $U$ of $A$ this forces every rounded point of the actual parity layer of $C$ to have three or seven half-odd coordinates and no odd quarters relative to $A$. Indeed four odd quarters would require two or three halves against the union of the two base parities. Relative to $E$ at most one half would remain, giving squared cost at most $3/4$ even with a parity correction. With no odd quarters the base parities require at least three halves, and four through six would leave one through three halves at $E$, also impossible. A point with exactly three halves exists by the upper bound $K(A,C)/4$. Let their set be $I$. If $V$ is the frame of $C$, then $U^\top V$ is half-integral by the row argument of [the rotation proof](../lead/layers/rotation.md), since $U^\top VD_7$ has only half-integral vectors. Its row sums are integers. The identity $s_U-s_V\in U\mathbb Z^7+V\mathbb Z^7$ there supplies points of the opposite class of $C$ with exactly the complementary half positions $I^c$ relative to $A$. Both parities are available by toggling with $V\mathbf1$.

Consequently $AC,BC,EF,EG$ use the same three-half rounding estimate on $I$ in frame $U$, and $EC,AF,BG$ use the four-half estimate on $I^c$. The horizontal rows use their own frames. All the planar estimates of [six.md](six.md) follow unchanged. For the internal estimates use Euclidean rather than $\ell^1$ norms after the first rounding inequalities. The $AE,CF,CG$ comparisons bound the full Euclidean differences by $7H/2$ apiece in either frame. The restrictions of $v_C$ to $I$ and $v_F$ to $I^c$ in frame $U$ have norms at most $6H$ and $16H$. Using $CF$ bounds both full norms by $(6+7/2+16)H$ and $FG$ adds at most $\sqrt7H$ for $G$. Thus the paired inequality $[ABC]+[EFG]\ge1+t/1000$ persists, and $d_J+d_{J'}\ge t/2000$.

## 5. Forcing and summing

Use the same $g_p,\mu$ as in [the effective proof](effective.md), with the above diagonal-cut convention. At $g_p<10^{-18}$, the estimates of [the companion argument](companion.md) on all incident critical groups hold with $-\tau$ as above. The only possible change to the small-mass star is that a short side can end at a diagonal. Its normal then makes angle within $10^{-10}$ radians of $\pi/4$ with the diagonal normal. Indeed the angle is at least $\pi/4$ and at most $A(1+a,r)+100\cdot10^{-18}\le\pi/4+10d^2/4+10^{-16}$. The diagonal circle half-angle is at most $2d$ by its squared length. Following the sequence to the next compact direction still gives two short edges at right angles to within $10^{-10}$, since each end contributes either the short circle half-angle or this short-diagonal gap, and intervening arcs and long circle half-angles have total at most $10^{-16}$. More explicitly, $d\le8\cdot10^{-14}$ and each angular error in the two end contributions is below $10^{-11}$. The retained short ray is between these directions because its own half-angle is at most $\pi/4$. The other gaps between consecutive compact directions are critical angles, all less than $\pi/2$. Compact directions exist, since otherwise the $2\pi$ angular width could not be spent with no blocks and only long sides.

In [the companion test](companion.md#the-second-site), the covering site $P$ has small mass and satisfies $|P-C|<1.084$. The pair is a link. To verify relevance, choose a compact neighbor $Q$ at $P$ making angle at most $46^\circ$ with $PC$, available by the preceding gap bound. If $Q=C$ the cut edge itself proves the claim. Otherwise $|PQ|<1.13$ and $|QC|\le1.13$ by the cosine rule, maximizing the convex quadratic over the corners of $[0,1.13]^2$. Thus the three points fit in an open $R$-disk. Indeed for an acute triangle the largest angle is at least $60^\circ$ so its circumradius is at most $1.13/\sqrt3<R$, and otherwise the longest side supplies a diameter. This proves relevance also in the collinear case.

The remaining geometric proof is unchanged. The Hamming comparisons there require only the classes of the original base and apex, the covering site, and at most one more class in its sector. The opposite class is uniquely characterized by $K=7$. The forced six-site configuration is connected by links in the actual set, since the original and new critical groups are link triangles and $PC$ is a link. This proves $\mu(B(o,2))\ge10^{-18}$ at every unmatched group.

We conclude as in [the summation](effective.md#3-paying-for-all-unmatched-triangles), since
$$
 14^6(10^{-27}+\tau)<10^{-18}/4 .
$$
This yields all terms of (E). Restriction to a finite set can only remove relevant pairs, so the estimate holds on arbitrary windows. The usual [cube count](../a01/README.md) completes the density proof.
