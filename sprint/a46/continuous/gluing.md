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
