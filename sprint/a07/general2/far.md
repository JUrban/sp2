# Angular constraints using every short anchor

Consider complete independently oriented $D_7$ layers at separation $\sqrt2$ over a plane. At a given projected point $p$ let $g,t$ be the two nearest distances in increasing order, with missing entries infinite. The ordinary Voronoi cell in the disk of radius $1/2$ has area **at least $0.497$** if
$$
 g+t\ge9011/8192.
$$
This part requires no truncation beyond $1/2$.

## Pairwise bounds

By [the ordinary disk estimate](../../../geometry/planar9.md) we may assume $g<1/\sqrt2$. Every projected distance is at least $1/2$. Any layer at distance below $1/\sqrt2$ from $p$ has the same translation lattice by [the orientation argument](../../a01/general.md). Call such a neighbor an anchor. Work with the neighbors of $p$ of radius strictly below one. By [the three-layer lemma](../../../geometry/weak-triples.md) two such neighbors of radii $x,y$ have squared distance at least
$$
 d=\min(1,5/2-x^2-y^2).
$$
In particular all their distances from any anchor are at least one, apart from the anchor itself. Use also [the sharper moment](../triangle.md#the-sharp-disk-threshold-for-three-gaps-below-one), which says that the sum of the three squares plus their maximum is at least $7/2$ if all three gaps are below one. This improves the bound to
$$
 d=\min(1,Z/2,Z-\max(x^2,y^2)),\qquad Z=7/2-x^2-y^2.
$$
This indeed strengthens the first bound since $\max(x^2,y^2)\le1$ and the branch $Z/2$ matters only if $Z\le2$.

The following version of [the odd-coset bound](../general.md) is useful both here and in [the close-pair case](near.md). Choose a frame for the translation lattice at $p$ and use a representative shift for each neighbor. When comparing with $p$ or another layer with that translation lattice, any point of a neighbor can serve as representative by completeness. The same holds for any representative in the closure modulo $D_7$ by continuity.

Relative to an anchor, let $Q$ denote the sum of squares of coordinate rounding errors of such a representative, $m$ the greatest absolute error and $S\le2$ an upper bound on the sum of absolute errors. Write $D$ for squared distance to $D_7$, $w$ for distance to its odd integer coset. Then $D,w^2$ are $Q,1-2m+Q$ in some order. We have $Q\le Sm$ and $w\le1$. For any upper bound $c\ge1$ on the squared planar distance to this anchor, $D\ge2-c$ and
$$
 w^2\le
 \begin{cases}
 \min\left(\dfrac{(c-1)S}{2-S},\left(\dfrac{c-1}{0.377(2-S)}\right)^2\right),& c\le2-S/2,\\
 1-\dfrac{(2-c)(2-S)}{S},& c>2-S/2 .
 \end{cases}
$$
Here $c$ may be capped at two. Use $w\le1$ when $S=2$. In our applications $S=0$ requires two neighbors both at radius $1/2$, so the squared planar gap is at most one, forcing odd rounding and $w=0$. In the first branch $D\ge S/2$, so $w^2=Q$ (if $D=Q$ equality forces $m=1/2$). Then $c-1\ge(2-S)m$ and $m\ge0.377w$. For the second branch, either $w^2=Q\le S/2$ or $w^2=1-2m+Q\le1-(2-S)Q/S$ with $Q=D\ge2-c$.

For an anchor of radius $x$ and another neighbor of radius $y<1$, one may take $S=\min(2,2x^2+2y^2-1)$. Indeed the sums of coordinate rounding errors with $p$ are at least $4-2x^2,4-2y^2$ by [the rounding estimate](../../../geometry/weak-triples.md), and all three sums together are at most seven by the circle triangle inequality. The checker uses the stronger bound $7-A(x)-A(y)$ from [the one-shift argument](sums.md#one-shift), with $x,y$ here replaced by upper endpoints. See [the implementation](sums.hpp). For $h=1-x^2\ge0$, $k=\lfloor4(1+h)\rfloor$, $j=\lceil4(1+h)\rceil$, define
$$
 A(x)=\min(k/2+\sqrt{1+h-k/4},1+\sqrt{1+jh}).
$$
Indeed use ordinary $S$ in that argument, with convex summand $f(s)=s^2$. The endpoint $M=1/2$ requires $Q\ge1+h$, giving the first bound by filling $k$ entries with halves. The endpoint $M=S/i$ requires $i\ge4(1+h)$ and $S\ge1+\sqrt{1+ih}$, giving the second bound. We always use this on actual radii below one so $M>0$ even for $h=0$. Round radicals down in length units.

If a pair of neighbors has upper bounds $u,v$ on $w$ relative to the same anchor, and at least one has the translation lattice at $p$, its squared planar gap is at least $2-(u+v)^2$ since two odd vectors differ by a vector of $D_7$. An upper bound $u^2<1/8$ for every representative implies that neighbor has this lattice by [the coordinate averaging argument](../general.md). Thus even a neighbor of radius above $1/\sqrt2$ can sometimes be used for this comparison.

## Finite calculation

Run `../../../venv/bin/python -B far.py 49700000 9011 2 8 3000000` from this directory. The [driver](far.py) uses python-flint and NumPy, compiling [far.cpp](far.cpp) with a C++17 compiler. The [log](far.log) records zero unresolved boxes. Lengths have denominator $K=8192$, with one full angle divided into $N=100000$ units. Use cosine lower bounds scaled by $10^9$ and rounded down via Arb. Costs have scale $10^8$. The cell area in the disk is at least
$$
 \pi/4-\sum_i\frac14\left(\arccos x_i-x_i\sqrt{1-x_i^2}\right).
$$
Use lower radii and round each cap cost up, rounding the baseline down.

The angular lower bound from a squared planar gap $d$ is
$$
 G(x,y,d)=\arccos\frac{x^2+y^2-d}{2xy}
$$
with cosine clipped to $[-1,1]$. Take upper radius endpoints for the improved three-layer bound. As in [the previous estimate](../general.md) its cosine comparison is valid because $d$ is nonincreasing and at least $|x^2-y^2|$ throughout the radius increase, so the cosine is nondecreasing by differentiation. In particular all angular gaps are at least $\arccos(3/4)$ and there are at most eight neighbors. With at most one neighbor the cap estimate suffices immediately. The code tries lengths 2 through 8 in circular order starting at a nearest neighbor, and by reflection can place a second nearest in any position from 1 to $\lfloor n/2\rfloor$ with positions counted from zero. The initial boxes cover the nearest radius from $4096/K$ to $5793/K$ and the remaining radii up to one. Tighten using the ordering of the first two radii and their sum bound.

For each ordered pair maintain a lower bound on the positive counterclockwise angular difference. Initialize with $G$ in both directions. Use a downward integer angle by comparing the rational cosine with the directed cosine table. Process arcs in increasing numbers of intervening list positions. Improve each bound by taking the maximum over every way of splitting its arc into two arcs at a list position and summing their bounds. If two opposite arcs have lower bounds summing to more than $N$, the box is impossible.

For every known anchor (including the first position), upper-bound the smaller angle to each other position by $N/2$ and $N$ minus the larger opposite-arc bound. This gives an upper bound $c$ for the squared planar gap. Using upper radii here is valid since the gap is at least one, so the cosine-law expression for the squared gap increases in both variables on increasing them from their actual values. Use the resulting odd-coset bounds to increase angular lower bounds among all other positions. For a fixed gap bound above the basic one at the upper radii, the angular comparison at the upper radii remains valid. Indeed take the maximum with the basic bound throughout the increase, which keeps the squared gap bound at least the absolute difference of the radius squares. Repeat for up to six rounds.

For small boxes of lengths 3 and 4 also split the possible directed angle from first to second nearest, restricted by the lower bounds already found on its two arcs, into intervals of width at most 750 units (80 for box widths at most three). Add the interval as lower bounds on the two directed arcs before running the same test. A box closes by contradiction only if all angular options fail. Bisect any remaining unresolved radius box on a widest coordinate. The integer tests round squared gap bounds down for lower estimates, up for upper estimates. Products are below $10^{18}$ and the square root upper bound is checked by squaring.
