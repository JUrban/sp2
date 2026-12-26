# Combining ordinary cells and twofold allocations

The [ordinary criterion](caps/README.md) and [three-edge criterion](combined/README.md) have quite different exceptions. They can operate simultaneously even with overlap between their respective regions. Here is an explicit test. No cross-pair shift comparisons are required.

**Planar theorem.** Split a finite set into two disjoint parts $A,B$. Require the three-edge hypotheses on $B$ alone. Put $D=3/5$, $K=5/4$. Form the following list of disks from $B$.

* At each site in $B$, take radius $D$.
* For each type I edge of squared length $X<113/100$ and each type O edge of squared length $X\le1.28$ in a critical triangle, take a disk centered at the edge midpoint with radius $\sqrt{1/2-X/4}$. Include all such short I edges, even if they do not occur in a critical triangle. A critical triangle has an I edge of square at most $1.02$ and two O edges of squares at most $1.28$.

Write $L(p)$ for the sum over disks in this list of their areas of intersection with $B_{1/2}(p)$. Use
$$
 C(x)=\tfrac14(\arccos x-x\sqrt{1-x^2})\quad(0\le x\le1),
 \qquad C(x)=0\quad(x>1).
$$
If
$$
 \sum_{p\in A}\left(\sum_{a\in A\setminus\{p\}} C(|p-a|)+\tfrac12 L(p)\right)
 \le |A|(\pi/4-1/2),
$$
then
$$
 |A|+|B|\le 2\,\mathrm{area}\left(\bigcup_{p\in A\cup B} B_{1/\sqrt2}(p)\right).
$$

**Proof.** Use the [three-edge allocation](combined/proof.md) on $B$. Its multiplicity $m$ is at most two almost everywhere and its integral is at least $|B|$. We claim that $m$ is bounded pointwise off boundaries by the sum of the disk indicators on our list.

Each retained occurrence at $z$ within distance $D$ contributes to the disk of its own site $b$. For an occurrence beyond $D$, take one of its [companions](../hybrid/binary/multiplicity.md#sites-retained-above-radius-d) $s$ on a short edge, or in a critical triangle. Put $d=|b-z|$, $e=|s-z|$ and $X=|b-s|^2$. For a short-side sector $D<d\le1/\sqrt2$ and $e^2\le d^2+X(1-\sqrt2 d)$. Consequently
$$
 d^2+e^2\le2d^2+X(1-\sqrt2 d)
 =1-(1-\sqrt2d)(1+\sqrt2d-X)\le1.
$$
For an added critical sector, use the short companion at a short endpoint and either short endpoint at the apex. The companion bounds there give $d\le0.633$, $e\le0.715$, again giving $d^2+e^2\le1$. Thus
$$
 |z-(b+s)/2|^2=(d^2+e^2)/2-X/4\le 1/2-X/4.
$$
Charge the occurrence to this midpoint disk. Two occurrences charged to the same edge would be at its two endpoints. This is impossible since the edge is selected and the two sites cannot both be retained off their bisector. This proves the claimed bound on $m$.

For $p\in A$ take the ordinary Voronoi cell of $p$ **among $A$ only**, clipped to $B_{1/2}(p)$. Its area is at least $\pi/4-\sum_{a\ne p}C(|p-a|)$, with the sum over $A$. On each such cell assign weight $2-m$. The cells are disjoint up to ties. Their combined weight integrates to at least
$$
 \sum_{p\in A}\left(\pi/2-2\sum_{a\in A\setminus\{p\}}C(|p-a|)-L(p)\right)\ge|A|.
$$
Adding $m$ now proves the theorem.

**Layer consequence.** For complete parallel $D_7$ layers at separation $\sqrt2$, use the same test pointwise or on average, with independent frames allowed in $A$. For an infinite set, one can impose the pointwise test for each $p\in A$ using the full set and a fixed classification on $B$. Restricting to a finite window decreases all the costs. Alternatively the finite test can be used in growing windows with a total excess that is little-oh of the window area. Either way the [window count](../../a01/README.md) gives upper number density at most one.

In particular suppose all distances between $A$ and $B$ have square at least $K$. Then all $L(p)$ vanish. Indeed the center disks are disjoint from $B_{1/2}(p)$ since $D+1/2<\sqrt K$. For a midpoint of a listed edge write $t=\sqrt{1/2-X/4}\le1/2$. Its squared distance to $p$ is at least $K-X/4=3/4+t^2\ge(1/2+t)^2$. Thus one can simply use the [nearest-neighbor test](caps/README.md) on $A$ and the three-edge test on $B$. The same conclusion holds with cross distances at least $11/10$ if the mean of the two squared distances to each short I edge is at least $K$. For the O edges $t\le\sqrt{3/16}<0.44$, so $1.21-X/4=0.71+t^2\ge(1/2+t)^2$.

**Example with overlap.** Take three sites in $B$ at $(0,0),(1/2,0),(-1/2,0)$ with respective shifts $0,h,h-e_1$ for $h=(1/2,\ldots,1/2)$. The last two form a unit I edge, the other two pairs have type N with $h_{pq}=1/4$. Add one site in $A$ at $(0,1.09)$ with shift $(1/2,1/2,1/2,1/4,0,0,0)$. Its three internal squared distances are $13/16$, so the packing condition holds. The only positive overlap cost comes from the center disk at the origin. Its intersection lies inside a cap of the radius-$1/2$ disk cut by a line at distance $1.09-0.6=0.49$ from its center. Hence the cost is below $C(1/2)$ and the test holds. At the origin the ordinary cap sum exceeds $\pi/4-1/2$, and the added site has rounding sum $7/4$ to every site of $B$, outside the [three-edge continuous-shift corollary](combined/README.md#application-to-common-frame-d7-layers-in-dimension-nine). The example can be repeated at a large period.

## Automatic gluing across a gap of 1.1

**Theorem.** Take complete parallel $D_7$ layers at separation $\sqrt2$ and split their projected sites into $A,B$. Assume the [ordinary nearest-neighbor test](caps/README.md) on $A$ alone, the [three-edge hypotheses](combined/README.md) on $B$ alone, and all cross distances at least $11/10$. Then the upper number density is at most one. This needs no further mean-square condition, even on short edges.

First record a refinement of the [cap proof](caps/README.md). Work at a site $p$ of $A$ using its neighbors within distance strictly below one in $A$. If there are at least two such neighbors and the angles between successive bearings include a gap of at least **three radians**, then
$$
 \sum_{a\in A\setminus\{p\}} C(|p-a|)\le \pi/4-1/2-1/100.
$$
This is verified by the extra cases of [the cap checker](caps/check.py) with `OPENING=3`. The weak triple bound rules out six or more neighbors since $3+5G(1,1,1/2)>2\pi$. For each cyclic order, the sum of the angular lower bounds excluding a largest one must be at most $2\pi-3$. In the directed-arc propagation try every choice of the gap and impose the lower bound three on that directed arc. The cap slack test decreases the allowed charge sum by $1/100$. Here even radii above $1/\sqrt2$ must be checked, so no automatic deletion of such boxes is used. Accordingly the nearest-neighbor hypothesis itself is used only when the first **upper** radius is below $1/\sqrt2$, and the orientation of the nearest site is enumerated when necessary. These changes give the claimed bound by the same covering argument.

We prove the pointwise condition in the gluing theorem above. The only possible positive costs in $L(p)$ come from short I edges, by the center and O disk estimates already given. For such an edge $qs$ put $g=|p-q|$, $h=|p-s|$, $X=|q-s|^2$, $t=\sqrt{1/2-X/4}\le1/2$ and $l=|p-(q+s)/2|$. Positive overlap forces
$$
 (g^2+h^2)/2=l^2+X/4 <(1/2+t)^2+X/4=3/4+t\le5/4.
$$
It follows that $1.21\le g^2,h^2<1.29$. The cost from this midpoint to $L(p)/2$ is below $0.0014$. Indeed $l^2\ge0.71+t^2$. Among points $z$ with $|z-p|=u\le1/2$, the midpoint disk requires projection of $z-p$ on the unit vector toward the midpoint at least
$$
 \frac{u^2+l^2-t^2}{2l}\ge \frac{u^2+0.71}{2\sqrt{0.96}}.
$$
The expression increases with $l$ on the stated range and $0.71+t^2\le0.96$. Thus the overlap is contained in the lens with two radii $1/2$ and separation $\sqrt{0.96}$. Its area is $2C(\sqrt{0.96})<0.0028$.

To count these edges, take bearings at $p$ of their endpoints. The comparison constants below are also verified in the cap checker.

* Any two distinct endpoints have angular distance above $0.44$, by projected separation at least $1/2$. For the two endpoints of one edge the angular distance is between $0.9$ and $1.1$ by $1\le X<1.13$. Use the cosine law at the extreme equal radii $\sqrt{1.29}$ or $1.1$ as appropriate, valid since $1.29-1.21<1/4$. Direct each such edge along the shorter arc counterclockwise. Each endpoint starts at most one edge since $1.1-0.9<0.44$. There are at most 14 endpoints.
* An endpoint is separated by more than $1.05$ from every bearing to an $A$ neighbor of radius $x<1$. The cosine is at most $(x^2+0.08)/(2.2x)\le1.08/2.2<\cos(1.05)$ for $1/2\le x\le1$. Thus each directed edge and its two flanking intervals of length $1.05$ lie inside one gap between successive $A$ bearings. Such a gap has length above three.
* With two or more $A$ neighbors each gap has length $w\le 2\pi-G(1,1,1/2)$. The eligible start bearings inside this gap range over an interval of length at most $w-3<6(0.44)$, giving at most six starts. If there are two gaps of length above three then each has $w<2\pi-3$, giving just one start per gap. No third gap of that size is possible.

For at most one $A$ neighbor the total cost per site is bounded by $C(1/2)+14(0.0014)<\pi/4-1/2$. For at least two, if any midpoint contributes, the refinement gives slack at least $1/100>6(0.0014)$. If none contributes, the ordinary bound suffices. This proves the pointwise gluing condition throughout.

## Different twofold allocations at distance 1.2

The part $B$ in either theorem above may itself be partitioned into **arbitrarily many groups** with all intergroup distances at least $6/5$. Impose the three-edge hypotheses separately within each group. Make no classifications or consistency requirements between different groups. Combine their disk lists when computing $L$. In particular, different groups could use genuinely different shift frames or different sufficient criteria for the three-edge theorem.

It suffices to prove that taking the union of the separate twofold allocations still gives multiplicity at most two. This needs only minimum within-group separation $1/2$ and the following properties proved in [the companion argument](../hybrid/binary/multiplicity.md#sites-retained-above-radius-d) and [the variable cutoff bounds](large/multiplicity.md). At a point $z$ off ties and boundaries, call an occurrence near if the distance of its site to $z$ is below $D=3/5$, far otherwise. Each far occurrence has a companion in its own group. Their distances to $z$ both lie in $[3/5,3/4]$, and their bearings at $z$ differ by at least $\pi/2$. This includes the critical sectors. The companion cannot also be retained because the pair is selected.

Near occurrences can belong to at most one group, by the triangle inequality. Far occurrences also belong to at most one group. In fact if two far occurrences were from different groups, take those two sites and their two companions. Every cross angle at $z$ exceeds $\pi/2$, since $2(3/4)^2<(6/5)^2$. The remaining two angles are at least $\pi/2$. This is impossible for four bearings, since the four consecutive gaps sum to $2\pi$.

It remains to consider a far occurrence and its companion from one group and a near occurrence from another group. Each of the two cross angles exceeds $2\pi/3$, since
$$
 (3/4)^2+(3/5)^2+(3/4)(3/5)<(6/5)^2.
$$
There cannot be two such near occurrences. Their mutual angle would exceed $\pi/4$ by separation $1/2$ and upper radii $3/5$. To see this, maximize squared distance over both radii in $[0,3/5]$ at angle $\pi/4$ with the additional restriction that each radius exceeds $6/5-3/4=0.45$ by the cross gap. Convexity reduces to the four endpoints, all below $1/4$. With the two far-side bearings and the two near bearings in circular order the total angle would exceed $2\pi$, since either all four gaps are cross gaps, or there are two cross gaps and two further gaps of at least $\pi/2$ and $\pi/4$ respectively.

There cannot be two far occurrences either. Each far occurrence and its companion must lie in an arc of length $2\pi/3$ opposite the near bearing. Their separation at least $\pi/2$ puts one in each end interval of length $\pi/6$. Each such interval contains at most one site of that group with radius in $[3/5,3/4]$, since two would have squared gap at most
$$
 (3/4-3/5)^2+(3/4)^2(2-\sqrt3)<1/4.
$$
Thus the only possible second far occurrence would be the first one's companion, which cannot be retained. This proves the claimed multiplicity. The area and midpoint arguments used only within-group data and remain unchanged.

## The six-layer ordinary-cell obstruction

This concrete use of the area test has overlap. It cannot be handled by the three-edge planar theorem on the whole set, even with arbitrary choices of its edge types and bounds.

Take [the six-layer obstruction](../../a07/general2/motif.md) in the order written there, naming its sites $p,q,r,t,U,V$. Thus $p$ is the origin and $V$ is the lower left site. Use $B=\{p,q,r,t\}$ and $A=\{U,V\}$. The two unit edges $pt,qr$ have type I. Use N with bound $1/4$ on all four other pairs of $B$. Each triangle has one I edge and two N edges with equal bounds, as required. The two midpoint disks have centers $(0,1/2),(0,0.047)$ and radius $1/2$. Both are disjoint from the radius-$1/2$ disks at $U,V$. Every cross distance exceeds one. A center disk meeting one of the ordinary disks therefore intersects it inside a cap at distance at least $1-0.6=0.4$ from its center. This cap has area at most $0.1(0.6)=0.06$ by enclosing it in a rectangle. At either site in $A$ the total cost is bounded by
$$
 C(1/2)+4(0.06)/2<\pi/4-1/2.
$$
This works also for copies at sufficiently large period.

To see why a single classification on the six sites is impossible, $pq,pr,UV$ are forced N with squares below $1/2$. Hence $qr$ must be I by the three-N sum condition and its unit length. The pairs $pU,pV$ have squares between one and $5/4$, so each is I or N. They cannot both be I by rule 1, and cannot both be N by rule 5 applied to $pUV$. By reflection take $pV$ to be N. In each of $pVq,pVr$ the edge opposite $p$ must be selected by the same three-N sum condition. Now $|V-r|^2<1.09$ forces that pair to be I, whereas $|V-q|^2<1.70$. The three sites $V,q,r$ lie in the open disk centered at $(0,-0.35)$ of radius $1/\sqrt2$, but their triangle has two I edges and sum of squared sides below four, contradicting rule 2. At the same time the full ordinary cell at $p$ has area below $0.49761$ by the linked calculation.

## Groups with no shift tests at all

The automatic gluing theorem has the following additional freedom.

* Among the groups $B_i$ separated by $1.2$, **groups of at most 500 sites need no hypotheses beyond the packing condition**. Continue to require distance at least $1.1$ from the ordinary part $A$.
* If every group has at most **750 sites**, no group requires any further hypotheses. Here the ordinary part $A$ may still be present.
* For a finite set $F$ of at most **7400 sites** of arbitrary independent orientations and shifts, the sharp finite assertion $|F|\le 2\,\mathrm{area}(\bigcup_{p\in F}B_{1/\sqrt2}(p))$ holds without extra conditions.

Here is a common argument. Write $U_F(r)=\bigcup_{p\in F}B_r(p)$ and $n=|F|>0$. By the [unconditional cell bound](../../a07/general2/README.md) at commit `2f1062e`, each ordinary cell in the disk of radius $0.55>9011/16384$ has area at least $109/220$. In fact if $k$ sites fail the [nearest-neighbor test](caps/README.md) on $F$, and $j$ of the other sites have the extra empty angle of at least three radians, then
$$
 \mathrm{area}(U_F(0.55))\ge n/2-k/220+j/100.
$$
Sites with fewer than two neighbors below one may be included in $j$, using $C(1/2)<\pi/4-0.51$. By the planar Brunn–Minkowski inequality and $U_F(r)=U_F(0.55)+B_{r-0.55}(0)$ for $r>0.55$,
$$
 \sqrt{\mathrm{area}(U_F(r))}
 \ge \sqrt{n/2-k/220+j/100}+\sqrt\pi(r-0.55).
$$
Thus the sharp area $n/2$ follows when
$$
 0.00323\max(0,k-2.2j)\le \sqrt{\pi n}(r-0.55),
$$
by rationalizing the difference of the two square roots and using $1/(220(\sqrt{1/2}+\sqrt{109/220}))<0.00323$. Even with $k=n,j=0$ the condition holds in each row below, directly by squaring with $\pi>3.14$.

| Maximum $n$ | Radius $r$ |
|---|---|
| 500 | 0.5908 |
| 750 | 0.6 |
| 7400 | $1/\sqrt2$ |

For the first two rows assign weight two throughout $U_F(r)$ for each such group. These unions are disjoint up to boundaries between distinct groups since $2r\le1.2$. They are disjoint from the ordinary clipped cells of $A$ since $r+0.5\le1.1$. In the first row they are also disjoint from the twofold regions of the remaining groups. Indeed $r+D<1.2$, and the midpoint of any listed edge in another group at distance at least $1.2$ from $F$ has squared distance from every site in $F$ at least
$$
 1.44-X/4=0.94+t^2>(0.5908+t)^2,\qquad t=\sqrt{1/2-X/4}\le1/2.
$$
This proves the claims. For the infinite-set applications one can always use the cardinality bounds on arbitrary finite subsets of the indicated groups. The more flexible $k,j$ test suffices when it holds on each group piece in growing windows, or when applied to whole groups of uniformly bounded diameter with a bounded enlargement of the windows.

## Periodic equality for automatic gluing

Assume the projection and partition in the automatic theorems are periodic, allowing a period to permute the groups $B_i$ with their assigned methods. At density one, either all sites are in the ordinary part $A$, or there is just one group with a three-edge classification and no ordinary part. In the first case [the square-grid classification](caps/equality.md) applies. This statement concerns the automatic separation conditions, not arbitrary weighted overlap tests.

Indeed all area slack or multiplicity deficit bounded below on a recurring bounded neighborhood is incompatible with density one. Apply the finite area argument in growing squares. The total excess available when the planar density is two is little-oh of the square area. The fully interior translates of any fixed neighborhood include a disjoint family of positive density. The argument does not require the edge classifications themselves to be periodic.

Any finite group using the size allowance has a strict positive area excess by the strict numerical inequalities in the expansion proof, so cannot occur. For an ordinary site any midpoint cost forces a strict net surplus by the empty-angle proof. Even if the actual qualifying edges vary, the upper bound $6(0.0014)$ is uniformly below $1/100$ and the case with at most one ordinary neighbor likewise has strict margin. Consequently every site of $A$ has zero ordinary cap slack. If nonempty this set propagates a complete square grid by [local stability](caps/equality.md#a-local-estimate), leaving no room for another group.

Finally suppose there are at least two twofold groups and no other parts. Take a closest pair $b,c$ from different groups, of distance $d\ge1.2$. The minimum is attained by periodicity and local finiteness. Their midpoint $z$ is at distance $d/2\ge0.6$ from each. Every other site $w$ has
$$
 |w-z|^2=(|w-b|^2+|w-c|^2)/2-d^2/4\ge d^2/4+1/8
$$
since at least one endpoint belongs to a different group and both distances are at least $1/2$. Slightly displace $z$ perpendicular to the segment $bc$. An open set of such nearby points has no near occurrences.

At $z$, for each group take one of $b,c$ outside it, say $c$. A site in the group at radius $v\in[0.6,0.75]$ makes an angle with $c$ of cosine at most
$$
 \frac{v^2-3d^2/4}{vd}\le-0.575<-1/2.
$$
This bound by $-1/2$ persists for all nearby observation points and sites in that radius range, by the strict margin in the cosine-law comparison. Thus each group's potential far occurrences and companions lie in an arc of length $2\pi/3$. As in the twofold gluing proof at most one far occurrence of that group is possible, and two groups cannot both supply far occurrences. Therefore on a recurring open set the total multiplicity is at most one. This rules out equality.
