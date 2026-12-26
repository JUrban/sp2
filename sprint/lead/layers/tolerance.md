# Sharp density for layers with shifts near the half-grid

**Theorem.** There is an absolute $\epsilon_0>0$ with the following property. Take a packing at minimum separation $\sqrt2$ formed by full $D_7$ layers over the plane in nine dimensions. Assume a common translation lattice and suppose the shifts, in its coordinates, lie within Euclidean distance $\epsilon_0$ of a common translate of $\tfrac12\mathbb Z^7$. Then the upper number density is at most one. The [four-shift construction](../../../local/d7-four-shift-fibers.md) attains it.

The tolerance is not evaluated here. The proof uses the [half-grid theorem](../../a46/hybrid/binary/README.md), in particular its [multiplicity](../../a46/hybrid/binary/multiplicity.md), [angular accounting](../../a46/hybrid/binary/area.md) and [limiting sectors](../../a46/hybrid/binary/slack.md). Two issues arise at equality. A short mixed triangle may now lose area, and a nominal diagonal of a square may have length less than $\sqrt2$. We treat the triangles in complementary pairs. For the diagonals we first ignore a potential overlap and then pay for it from the two short edges of a corner.

## 1. Assignment and separation

Work with a finite set $P$ of projected sites. Use the exact labels and errors of [the paired area lemma](pair.md), with $\|u_p\|\le\epsilon$ for all $p$ after subtraction of a common shift. We prove for all sufficiently small $\epsilon$ that
$$
 |P|\le 2\,\operatorname{area}\left(\bigcup_{p\in P} B(p,R)\right),\qquad R=1/\sqrt2.
 \tag{1}
$$
This suffices by the same enlarged-square count. All pairwise gaps have the binary lower bounds on their squares up to $O(\epsilon)$, so there is a uniform bound on the number of sites in every bounded disk. For shifts of the same word and opposite integer parity,
$$
 X=|p-s|^2\ge 1+\|u_p-u_s\|_\infty
 \tag{2}
$$
by the rounding bound, for $\epsilon$ small. Same word and like parity give $|p-p'|^2\ge2-\|u_p-u_{p'}\|^2$.

Keep the terms *selected* and *negative triple* from the half-grid theorem, so selection is decided solely by Hamming distance at most three. Make its assignment with these modifications.

* Temporarily omit all bisector cuts for pairs of identical word and like parity. Call these pairs diagonals.
* The short directions are precisely opposite-parity, identical-word directions with $X<T=5/4$. All other included directions of square at most $C=1.44$ are ordinary compact, even for Hamming distance three and square slightly below $T$. Keep the other cutoffs, in particular $D=3/5$, unchanged.
* When finished, delete the common parts of the two assigned regions for every diagonal, from both participants. Denote the final pieces by $V_p^*$.

All retained regions are measurable and boundaries and ties can be discarded. Before the final deletions the multiplicity proof excludes any retained negative triple. Indeed, the first rule through radius $D$ is unchanged. Above $D$ a short side still supplies a companion as in that proof, with the same radius and angle bounds. Critical triangles have the same strict support bounds by continuity. In each of the angular exclusions, all cyclic sums, splitting comparisons and endpoint monotonicity checks with strict margins hold for small $\epsilon$ by the finite closed-box checks in [multiplicity.py](../../a46/hybrid/binary/multiplicity.py). In particular $0.75^2-0.29^2<1/2$ and $0.715^2-0.15^2<1/2$ leave slack. The original radii lower bounds $0.15,0.29$ persist by their strict derivations. The companions need not themselves retain the test point. Omitting diagonal cuts thus does not affect these exclusions. Since any surviving pair is now unselected, the final multiplicity is at most two.

## 2. Area accounting away from equality

Here and below, saying an estimate persists by a strict finite check has the following precise meaning. If it failed at arbitrarily small positive tolerances, choose a sequence with fixed discrete choices, such as labels and a given case in the proof, and take convergent subsequences of the bounded positions. The limits satisfy all the weak binary constraints in the closed boxes of that check. The checked functions are continuous there, with the cosine clipped as in the binary proof, so even equality in the failing direction would contradict the strict check. Finitely many such tests give a common tolerance. We give details on which endpoint issues require additional reasoning.

Compact bisectors still contain their feet strictly in the active sides since $C-1<1/2$. Short sides may meet one another, dealt with below. At an interior meeting of a short and another bisector, the second either comes from another short direction or has a different word. Indeed a pair of identical-word neighbors of opposite parity to the center have mutual square at least $2-O(\epsilon^2)$. In the limit a meeting within radius $R$ would force their common chord to be a diameter, the angle at the center a right angle, and both incident squares one. Thus such a meeting with a direction of square at least $T$ is impossible.

For a mixed corner retain the notation $X,Y,c$ of the binary proof. It has $1\le X\le T$, $T-o(1)\le Y,c<2$. The legs to the third vertex remain selected since the two base words agree. The triangle is acute. Indeed each greater side square is less than two while the sum of the other two exceeds two, and the base comparison is immediate. Whenever regrouping or transfer is needed, $Y\le C$ and $c\le1.6$ after a possible interchange. The triangle then occurs at all three vertices, with no fourth selected competitor even at a tie. To see the required strictness in the limit, its squared circumradius is at most $L(T,C,1.6)<1/2$. In [the mixed-corner lemma](../../a07/mixed.md#regrouping-the-mixed-triangle), the half-angle lower bounds at this smaller radius are strict compared with those at $R$. In the base sector a fourth selected competitor would require the angle opposite the base to be strictly greater than $\pi/3$, impossible for a smallest side, also when $X=T$. In either other sector the strict ratio contradiction of that lemma uses only the upper bound $1.6<7/4$ on the corresponding square. This proves persistence of regrouping and transfers.

Use the same charges $A,J$ and units $\beta/2$ as in [the area proof](../../a46/hybrid/binary/area.md). Keep the full-angle reservations for all grouped corners, recording the surplus of critical groups separately. These comparisons persist with uniform slack in every strict case.

* In [charge.py](../../a46/hybrid/binary/charge.py) the noncritical group and three mixed-corner tests include their threshold endpoints. The strict bounds on the short and ordinary charges and on the transferred ordinary charge also persist. The mixed-corner radii remain strictly above $D$ because $L(1,T,T)>D^2$.
* Reservations in gaps between active directions without a short side have the same strict comparisons. On the outer circle all ordinary compact endpoints have half-angle greater than $.5$. A short side ending on the circle has unchanged comparison by (2).
* All block tests in [conflicts.py](../../a46/hybrid/binary/conflicts.py) persist. For clarity, in a negative block allow each Hamming lower square to decrease by a uniform $o(1)$ in the angular bounds, using rectangle minima for the mutual angles. The eligibility test $\gamma<f(x,D^2)+f(y,D^2)$ and the cost integral use actual distances. Start that integral at $5/18-o(1)$ by the centroid argument. The change costs $o(1)$. The inequality paying the charge from free width has a positive uniform margin even at limiting equality of the eligibility test. The subdivision program either excludes a closed box by a strict angular comparison or certifies this strict margin using an upper sum. The incidence exclusions, including the $1.38$ exception, and the $0.399$ and $0.55$ endpoint clearances have the same strictness. Potential endpoints have mutual square at least $1/2-o(1)$ and radial difference at most $1.2-\sqrt{1/2}+o(1)$, so cannot share a bearing. The block interiors thus remain disjoint. Only the treatment of two meeting short sides remains to be specified.

## 3. Short corners and diagonal deletions

Suppose two short sides with neighbors $s,t$ meet inside the disk, with incident squared lengths $X,Y$ and common squared endpoint radius $r$. In the limit they give the diameter case already described, so $X,Y\to1$ and $r\to1/2$ uniformly as $\epsilon\to0$ whenever such corners occur. Since their chord has squared length at least $2-\|u_s-u_t\|^2$,
$$
 0\le 1/2-r\le \|u_s-u_t\|^2/4
 \le O(\epsilon)(X-1+Y-1)
$$
by (2). The angles of these two half-sides are $f(X,r), f(Y,r)$ and sum to their gap. For a circle endpoint,
$$
 f(X,1/2)-A(X,1/2)
 =\big(\sin(2f)/4-f/\pi\big)/\beta\ge c_0(X-1)
$$
with $c_0>0$ uniform on $1\le X\le T$. Indeed $f=f(X,1/2)$ stays positive and decreases from $\pi/4$ with nonzero derivative there, and $\sin(2f)>4f/\pi$ for $0<f<\pi/4$. Both functions have bounded $r$ derivatives near $(1,1/2)$. Consequently the **sum** of the two charges at a new interior corner is at most
$$
 f(X,r)+f(Y,r)-(c_0/2)(X-1+Y-1).
$$
Reserve $f(X,r)-(c_0/2)(X-1)$ and its counterpart, decreasing $c_0$ if needed. These widths are positive, lie in the gap and are below $1.06$, as required by the negative-block argument. Their unused widths work exactly as in the circular case.

Now consider a deleted overlap of positive area between the provisional regions of diagonal partners $p,p'$. Its area is at most $O(\|u_p-u_{p'}\|^2)$, even by bounding the lens width $2R-|p-p'|$ times its diameter. Both sites cover points approaching the midpoint, at radii tending to $R$ as $\epsilon\to0$. Thus $p$ covers such a point through a short side with neighbor $s$, since critical sectors stop below $.633$. In the limit $|p-p'|=\sqrt2$ and the angle from $ps$ toward $pp'$ has cosine at least $\sqrt{X/2}$ by the short-side bound. Hence in that limit
$$
 |s-p'|^2\le2-X,\qquad X=|s-p|^2\ge1 .
$$
But $s,p'$ have identical word and opposite parity. Thus both distances $|s-p|,|s-p'|$ tend to one. In particular both actual pairs are short for small enough $\epsilon$. By (2) each such loss is bounded by
$$
 O(\epsilon)\big((|s-p|^2-1)+(|s-p'|^2-1)\big).
$$
Including both participants and summing, these losses cost at most $O(\epsilon)\mathcal L$ where
$$
 \mathcal L=\sum_{\{p,s\}\ \mathrm{short}} (|p-s|^2-1).
$$
In fact every short edge is used only a bounded number of times, by uniform local separation.
