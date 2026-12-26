# Combining the two assignments

Use [the three-edge criterion](README.md) with $D=3/5$, $d=D^2$, $R=1/\sqrt2$, and write $E=1.38$. Invoke the previous directed checks as indicated below. Run the new [check.py](check.py) with `venv/bin/python -B sprint/a46/continuous/combined/check.py` at repository root for the extra comparisons. See [check.log](check.log).

## Assignment and corners

Keep the $R$-disk at $p$ cut by all selected bisectors as in [the binary proof](../../hybrid/binary/README.md). Two selected neighbors have mutual squared gap at least $1/2$ by rules 1 and 3. Consequently all compact selected directions $X\le C$ are active and have their perpendicular feet in the relative interiors of their sides.

Use [the variable cutoff assignment](../large/README.md#proof-of-the-planar-theorem) with three N edges defining a negative triple. Short means type I and $X<T$. The one additional assignment above radius $D$ is to keep both half-side sectors of every incident critical mixed corner in full. A mixed triangle has one short I edge and two O edges, with squared sides $X,Y,c$ in this order. Critical means $X\le1.02$, $Y,c\le1.28$. Its squared circumradius is below $0.633^2$, less than the short cutoff $r_X=1/2-(9/10)(X-1)$. Thus the added sector on the short side agrees with the original prescription there.

At an interior corner involving a short side, the two other edges are selected by rule 1, so the triangle is either mixed or has at least two I edges. All grouped corners and transfers below are independent of any degeneracy outside their triangles.

* In a triangle of at least two I edges, a fourth competitor selected from any of its vertices is selected from all three by rule 1. This would give four points of mutual distances at least one in a disk of radius below $R$, impossible. Thus all three corners match.
* In a mixed triangle call the short endpoints $p,s$ and the apex $t$. A fourth competitor selected from $p$ or $s$ is selected from both. Neither relation can be I, since rule 1 would then give selection from $t$ as well and the same four-point impossibility. Thus the competitor has both squared gaps at least $K$ and the third at least $1/2$ by rule 3. If selected only from $t$ that relation must be O, and the other gaps have square at least $1/2$. These are precisely the inputs to [the mixed competitor exclusion](../../../a07/mixed.md#regrouping-the-mixed-triangle), on all boxes used for groups and transfers.

## Multiplicity

A violating retained triple $p,q,r$ forms a negative triangle, with at least one site above $D$. A site there has a first-kind or second-kind companion as in [the binary multiplicity proof](../../hybrid/binary/multiplicity.md). In the first case the companion is linked by I. In the second the site is the apex of a critical mixed triangle, and the two companions are its short endpoints.

For first-kind supports, replacing any members of the negative triple by their companions still gives a negative triple by repeated application of rule 1. The companions are all distinct, since a coincidence would force a selected pair in the original negative triple. Thus the multiple-support tests of [the variable cutoff proof](../large/multiplicity.md) apply verbatim, including the upper-radius justification. The same holds for the one-support separated order. For a single support with adjacent original and companion use the modulus of rule 1 in the same one-support adjacent test. The additional critical sector at the base endpoint also has companion radius at most $0.715$ and angle at least $\pi/2$ by the binary projection bound. For this sector the test `critical_adjacent` uses the independent squared radius bounds $0.633^2,0.715^2$, squared gap one between the pair and modulus at $1.02$. This gives the required cyclic contradiction.

At a second-kind support the two companions $s,t$ have the same selection status with either of $q,r$. An I link from a companion to one of these sites would force a selected pair in the original triple. Hence if either $q,r$ is selected with a companion, both comparisons to that site have square at least $K$. Use the four-point test in [the continuous proof](../proof.md#multiplicity). Otherwise put
$$
 l=\min(h_{sq},h_{tq}),\qquad m=\min(h_{sr},h_{tr}).
$$
Both are at least $1/2$ by rule 5. Their sum is at least $3/2-0.04$ since $s,q,r$ and $t,q,r$ are negative triples and the difference in either pair is at most $M(1.02)<0.04$. The five-point cyclic test `critical_apex` uses this weakened sum with eight intervals in each parameter as in the same continuous proof. All tests use radii up to $0.75$, so no pair beyond distance $1.5$ is needed.

## Charges on selected sides

Use the [variable cutoff charges](../large/area.md). Each O compact side pays $J(Y)$ on each half except on a critical mixed corner, where use $A(Y,r)$ with the actual endpoint square $r$ without clamping. For a grouped critical short half-side likewise use its actual charge without clamping. This agrees with the untruncated formula because the circumradius is below the short cutoff. These modifications are valid by the cap accounting of [the binary area proof](../../hybrid/binary/area.md). We show the charges fit as disjoint reservations, allowing transfers.

**Corners with at least two I edges.** By rule 2 the sum of squares is at least four, and any O edge in the triangle is long. Thus [the full capacity argument](../large/area.md#interior-triangle-cases) applies, including its transfers. The hypotheses on all compact sides there are satisfied because they are I. The angular reservations on these sides are at most $0.97$ and below $0.05$ on $X>E$.

**Mixed corners.** Use [the binary mixed group and transfer proof](../../hybrid/binary/area.md#mixed-corners), with $K=5/4$ playing the role of the original lower bound on $Y,c$. Group all three corners if both O edges are compact, reserving their entire angles. For a critical group the area is at least $1/2$ by monotonicity on the acute range. For a noncritical group the old estimate applies unless the short charge is increased by truncation or clamping. In that case the short charge is at most $\pi/4$, and $\pi/4+2J(K)<\pi/2$ suffices for the three corners.

Outside a group make the same $0.111$ transfer when $Y\le C$ and $C<c<1.6$, reducing the outgoing short reservation before clamping. If the short charge would increase by truncation or clamping use instead the bound $\pi/4$. For $Y>C$ we have $G(T,2,K)>\pi/4$. For $Y\le C,c>C$ we have $G(T,C,C)>\pi/4+J(K)$. Thus the reservations fit also with the transfer. Ungrouped short reservations have width at most $1.06$ by the original estimate, or the smaller bound $\pi/4$ when capped.

**Remaining gaps.** On an intervening circular arc each compact direction fits by its own circle half-angle as before. At a corner between two O directions use the same gap bounds and transfer allowances as in the binary proof. If one direction is I and the other O, and there is no short I or two-I case just considered, the remaining edge of the triangle is O by rule 1, so has square at least $K$. For both compact use $G(C,C,K)>J(T)+J(K)$. A compact I next to a long O uses $G(C,2,K)>J(T)$. A compact O next to a long I has room for the increased allowance $J(K)+0.111<0.399$ by the same angle bound. The incoming transfer of a mixed group always faces a long O edge, so no additional allowance is necessary in the compact pair test.

## Negative blocks

Fix a negative block $p,q,r$ with $x,y$ the incident squared lengths and $a,b,c$ the gap bounds for $pq,pr,qr$. Use the same eligibility test as [the continuous block proof](../proof.md#negative-blocks).

* For an intervening potential endpoint $s$, the pairs $qs,rs$ have lower bounds at least $1/2$, using rule 5 whenever unselected. The two bounds sum to at least $3/2$ by the same rule, or because one is at least one. Also $x+l,y+m\ge3/2$ with $l,m$ the corresponding bounds. Thus the [variable cutoff empty and far tests](../large/area.md#negative-blocks) apply.
* For a compact I direction $s$, $s,q,r$ is a negative triple by rule 1. Both its lower bounds to $q,r$ are at least $1/2$ and their sum is at least $3/2$. The variable cutoff empty test excludes $X_{ps}\le E$. A possible exception with $X_{ps}>E$ is neither short nor eligible for any transfer or group. It has charge below $0.1$ in all. Two such exceptional bearings would have mutual square at least one by rule 1, so the same angular separation argument excludes two exceptions.
* For a compact O direction use [the continuous general and weak tests](../proof.md#negative-blocks). If both comparisons are at least $1/2$, the two lower bounds sum to at least $3/2$ by rule 5 or by selection of one. Rule 4 gives $x+l,y+m\ge561/500$ when the corresponding pair to the endpoint is unselected, and otherwise its own squared gap at least one suffices. If one bound is below $1/2$, the other comparison must be O by rules 1 and 5. This is the weak test.

Thus blocks have disjoint interiors. The endpoint distances to compact O and short I directions exceed $0.399$ and $0.55$ respectively by the same continuous tests, using that for I we have at least $1/2$ in square against each endpoint. Therefore [the binary exclusion of grouped mixed corners](../../hybrid/binary/area.md#negative-triples) holds with the same upper angles for such corners. No ungrouped compact O charge can enter from outside a block.

Every remaining penetration at the $q$ end from a site $s$ uses an I direction, and $h_{sq}\ge3/2-c$ by rule 5. Each penetrating reservation is either at most $0.97$ for $X_{ps}\le E$, or at most $1.06$ for a short mixed reservation with $X_{ps}\le T$. Consequently the total penetration is bounded by the maximum of the two corresponding bounds, as in `penetration`. The test `spending` verifies the cost integral on the same three-variable boxes as [the variable cutoff proof](../large/area.md#negative-blocks), subtracting $0.1$ on every block for possible exceptions. This pays for all negative exclusions. Every comparison for a block involves only sites within $2D$ of its center, so all pairs lie at distance at most $4D=12/5$. All other estimates used shorter distances.

Summing the charges gives total area at least the number of sites. Multiplicity at most two proves the assertion.
