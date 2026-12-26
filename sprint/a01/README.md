# Local two-color area bound in nine dimensions

See also [the unrestricted layer estimate](general.md), valid without a coloring or gap hypothesis.

At separation $\sqrt2$ let the sites of a planar set $P$ support disjoint complete $D_7$ layers in orthogonal seven-space. The following sufficient condition allows the odd cycles in [the obstruction to global coloring](../../local/d7-odd-bond-cycles.md). It gives number density at most one under a local hypothesis. The unrestricted problem remains open.

## A planar theorem

Set $R=1/\sqrt2$. Give each pair at distance below $2R$ a bit, zero for "same" and one for "different". Assume

1. Same pairs have distance at least one.
2. On each triple contained in some open radius-$R$ disk, the three bits sum to an even integer. If the three bits are zero, the triangle has area at least $1/2$.

Then for every finite subset $F\subset P$,
$$
 |F|\le 2\,\operatorname{area}\left(\bigcup_{p\in F} B(p,R)\right).
$$

Global two-colorability is unnecessary. Even the triple test ignores triangles of large enclosing radius. In particular a square of side $L$ contains at most $2(L+2R)^2$ sites. Each layer has covolume two and a uniformly bounded tile diameter under independent rotations. Thus an aligned nine-dimensional cube of side $L$ contains at most $(L+O(1))^9$ centers. Covering growing balls by these cubes and then increasing $L$ gives upper number density at most one.

**Proof.** Work just with $F$. For each $p$ keep the disk of radius $R$ about it, intersected with the half-planes of points closer to $p$ than to each same neighbor, allowing equality. Call this region $V_p$. At a point $z$ off boundaries, sites in the open disk about $z$ admit two colors realizing all the bits. Indeed one can fix the color of a single site and propagate to all the others by the triple rule. Only the closest site of each color can retain $z$. Hence the multiplicity is at most two.

We prove $\sum |V_p|\ge |F|$, writing $|V_p|$ for area. Decompose each region into sectors from $p$ to its circular arcs and triangles from $p$ to the straight sides. Account for each piece by area and angular width at $p$. We need area at least $1/(2\pi)$ times width, after grouping some pieces.

Each arc has area per radian $R^2/2=1/4$. A straight side lies on a bisector of $p,q$. Split at the midpoint of $pq$. To justify this split, consider an endpoint in the disk interior. There it meets the bisector of $p,r$, and $p,q,r$ are all same by the triple rule. No fourth tied same site can occur, since among four points on a circle of radius below $R$ some chord has length less than one. The triangle has sides in $[1,\sqrt2)$, hence is acute. Its circumcenter therefore lies on the side of the line $pq$ containing $r$. The segment on the bisector heads from there toward the half-plane opposite $r$, because it avoids being closer to $r$. Thus this endpoint is on the correct side of the midpoint for the split. At a circle endpoint this follows from the disk itself. This proves that the midpoint belongs to the segment, including when both ends are on the circle. Zero-length sides can be discarded.

For a half-side ending on the circle, put $x=|p-q|$ and $\phi=\arccos(x/(2R))\in[0,\pi/4]$. The triangle from $p$ to this half-side has angular width $\phi$ and area
$$
 \frac{x^2}8\tan\phi=\frac{\sin(2\phi)}8\ge\frac{\phi}{2\pi}
$$
by concavity.

At each interior endpoint just considered, all three regions $V_p,V_q,V_r$ meet. In fact any strictly closer competitor of the same color at $q$ or $r$ would also be a same competitor at $p$, by the local coloring at the circumcenter. The same argument excludes extra ties in that color. Hence the six half-side triangles ending at this vertex group exactly into the original acute triangle, cut by its circumcenter and the side midpoints. Their total angular width is $\pi$ and their area at least $1/2$. Group separately by color if two such vertices coincide. Summing proves the claim. $\square$

## A shift test

Here suppose the layers have common translation lattice $D_7$. For a difference of shifts write $S$ for the sum of the seven absolute errors on rounding to $\mathbb Z^7$. Suppose for every projected pair closer than $\sqrt2$ that
$$
 S\le 3/2\qquad\text{or}\qquad S>3.
$$
This suffices for the theorem. Mark the first case same. The triangle inequality excludes exactly one different pair. Three different pairs are impossible because the three circular distances in any coordinate sum to at most one. A variant uses cutoffs $L$ and $\max(2L,7/3)$ in place of $3/2$ and $3$ for any $0\le L\le3/2$. One may also bypass these cutoffs by checking the bit rule directly and requiring $S\le3/2$ only on the same pairs.

For the metric claims let $m$ be the largest absolute rounding error, $Q$ their sum of squares, and $D$ the squared distance to $D_7$. If $S\le3/2$ then $Q\le3m/2$. For even rounded sum $D=Q\le3/4$, and for odd sum $D=1-2m+Q\le1-m/2$. Ties may be decided either way. Thus $s=2-D\in[1,2]$ is a lower bound for the squared projected distance.

Consider a same triangle in an open disk of radius $R$. Write the three $s$ values in increasing order as $1+p,1+q,1+r$. The Heron polynomial
$$
 H(a,b,c)=2(ab+bc+ca)-a^2-b^2-c^2
$$
is nondecreasing in each argument on $[1,2]^3$, so it suffices to show $H(1+p,1+q,1+r)\ge4$. For an actual triangle $H$ is sixteen times squared area.

* If $r<1/4$, all rounded sums are odd. Orient the three differences cyclically so they sum to zero. Their rounded vectors sum to a nonzero integral vector of odd coordinate sum. Thus the three maxima $m$ sum to at least one, and $T=p+q+r\ge1/2$. Therefore $H=3+2T+T^2-2(p^2+q^2+r^2)\ge3+3T/2+T^2\ge4$.
* For $r\ge1/4$ and $P=p+q\ge1/4$, reduce $r$ to $1/4$ and reduce $p,q$ nonnegatively to sum $1/4$. Then $H=4+2(5/4)(1/4)-(p-q)^2-(3/4)^2\ge4$.
* For $P<1/4$, the first two rounded sums are odd. Their errors add with sup norm at most $2P<1/2$, so the remaining difference rounds to an even vector. Its $D=C$ satisfies $C\le(3/2)(2P)=3P$. Consequently
$$
 H-4=2(2-C)P-(p-q)^2-C^2\ge4P(1-4P)\ge0.
$$

The threshold $3/2$ for the same-triangle comparison is sharp. Take the shifts $0,h,t$ with $h=e_1$ and $t=(1/2,1/2,1/2,\epsilon,0,0,0)$ for small $\epsilon>0$. The reference squares $1,5/4-\epsilon^2,5/4-\epsilon^2$ give area below $1/2$ and circumradius below $R$. The triangle with those sides supports these three layers. This limits the triangle test only.

The [four-shift construction](../../local/d7-four-shift-fibers.md) attains one and has $S\in\{0,7/2\}$. To see why local colors matter, in the [odd polygons](../../local/d7-odd-bond-cycles.md) take $\ell\ge23$ congruent to three modulo four. Only first and second chords can be below $\sqrt2$, since the third chord exceeds $(3-40/\ell^2)/2>\sqrt2$. The first two chord types have $S=7(\ell-1)/(2\ell)>3$ and $S=7/\ell<3/2$. Thus the local bound applies even though no global two-color assignment separates all the short pairs. At large $\ell$ these vertices also violate the [two-neighbor condition](../../geometry/planar9.md).

## An obstruction to ordinary Voronoi allocation

Even in the exact four-shift family the ordinary projected Voronoi area at one site can be less than $1/2$. Use labels modulo four as in the four-shift construction, meaning the shift is the label times the all-halves vector. Put label zero at the origin. Set
$$
 a=3/7,\quad b=-4/7,\quad u=144/145,\quad v=17/145.
$$
The six remaining pairs of projected point and label, in circular order, are
$$
 ((a,a),1),\ ((-v,u),2),\ ((b,a),3),\ ((-u,-v),2),\ ((b,b),1),\ ((a,b),3).
$$
The exact check [obstruction.py](obstruction.py) verifies the 21 separations, intersects each two consecutive bisectors, checks all six corners against all constraints, and sums the signed triangle areas. The central area is
$$
 \frac{60108259}{120228360}<\frac12.
$$
The cyclic normals have successive gaps below $\pi$, so the cell is bounded and those six distinct feasible corners exhaust it. The motif can be repeated at sufficiently large spacings. Further sites can only decrease this cell. Thus even using the full ordinary cell in place of a radius-$1/2$ truncation cannot suffice for a pointwise proof.
