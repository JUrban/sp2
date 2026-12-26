# A uniform upper bound for complete planar D7 layers in 9D

At separation $\sqrt2$ take complete $D_7$ layers over the plane with independent rotations and arbitrary shifts. Every ordinary projected Voronoi cell truncated at radius $1/2$ has area at least $477/1000$. Consequently the upper number density is at most $500/477<1.0483$ by covolume two and the [cube count](../a01/README.md). This improves [the earlier angular estimate](../a01/general.md). The sharp goal of one remains open.

## A single norm parameter

Fix a projected site $p$ and nearest neighbor $q$ of radius $g$. If $g\ge1/\sqrt2$ or there is no neighbor the [two-neighbor estimate](../../geometry/planar9.md) already gives the individual truncated area $1/2$. Otherwise $1/2\le g<1/\sqrt2$ and $p,q$ have the same translation lattice by the [orientation argument](../a01/general.md).

For another neighbor of radius $r<1$, consider points of its layer in the frame of $p,q$, modulo $D_7$. Choose a representative from the closure of this set, maximizing its distance $w$ to the odd integer coset relative to the shift at $q$. All lower bounds on internal distance to either of the first two layers persist by continuity. If this neighbor has another translation lattice then $w^2\ge1/8$. Indeed at least two coordinate projections vary modulo one by the [dual axis test](../../geometry/rotated-d8.md), and each has mean squared rounding error at least $1/16$ under Haar measure on the closure. A full circle has mean $1/12$. The mean on any translate of the order-$k$ subgroup for $k\ge2$ is at least $(1-k^{-2})/12$ by taking the variance of $k$ equispaced representatives in $[-1/2,1/2]$. Their squared rounding errors also lower-bound the squared distance to the odd coset.

Given radius upper bounds $g\le u$, $r\le x$, write
$$S=\min(2,2u^2+2x^2-1).$$
The sum of absolute rounding errors of the representative relative to $q$ is at most $S$ by [the circle estimate](../a01/general.md). Here the cap two uses the actual inequalities $g^2<1/2$ and $r<1$. Write $m$ for the largest error, $Q$ the sum of their squares, and $D$ the squared distance to the shift at $q$ modulo $D_7$. Thus $Q\le Sm$ and $w\le1$.

For a lower endpoint $a\le w$ we have, when $S>0$,
$$
 2-D\ge
 \begin{cases}
  1+(2-S)\max(0.377a,a^2/S),&2a^2\le S,\\
  2-S(1-a^2)/(2-S),&2a^2>S.
 \end{cases}
$$
In the odd rounding case $w^2=Q\le S/2$ and $m\ge\max(w/\sqrt7,w^2/S)$, so the first bound follows from $D=1-2m+Q$. In the even case $D=Q\le S/2$, sufficient in the first branch because the maximum is at most $1/2$. For the second branch use $w^2=1-2m+Q\le1-Q(2-S)/S$. The intervals used below have $S>0$.

## Angular constraints

For consecutive neighbors other than $q$, let $x,y$ be their radius upper endpoints, $b,b'$ their norm upper endpoints. Set $X=x^2,Y=y^2,Z=\max(X,Y)$. The squared distance has lower bounds
$$
 \min(1,5/2-X-Y),\qquad
 \min\left(1,\frac{6-2X-2Y}{3},\frac{6-2X-2Y-Z}{2}\right).
$$
These follow from [the three-layer sum](../../geometry/weak-triples.md) and [the sharper moment](triangle.md), since the unknown squared gap or the larger radius square is maximal. Use also $8/9$ if $Z<8/9$ by [the exact diameter](triangle.md). Finally use $2-(b+b')^2$ whenever
$$\min(X,Y)\le1/2\quad\text{or}\quad \min(b,b')^2<1/8.$$
The radius test is strict in effect as all positive radius upper endpoints are dyadic. In either case one neighbor has the common translation lattice, so its points realize all translations by $D_7$. The two odd approximations differ by a vector of $D_7$, giving the bound by the triangle inequality, also for the other representative taken in the closure.

Use the maximum of applicable bounds as $d$ and the angle $\arccos((X+Y-d)/(2xy))$ as a lower bound. If $d>(x+y)^2$ one may conservatively use $\pi$. The comparison with $q$ uses $u,x$ and the preceding bound for $2-D$. Increasing radii to upper endpoints is valid. For the latter comparison the distance bound is at least one. For the former, along the increase the maximum of the bounds decreases weakly and is at least $|X-Y|$ at every step. Indeed if $X+Y\le3/2$ the first bound is one, otherwise both squares exceed $1/2$ and that bound is at least $1/2$. Thus the cosine is nondecreasing by differentiation on each branch, with only upward jumps.

Mark a class with $x^2+b^2<1/2$. At most one marked occurrence is possible, since two would require $(x+y)^2+(b+b')^2\ge2$, contradicting the triangle inequality for the vectors of bounds.

## Replay

Run `venv/bin/python sprint/a07/frontier.py` from the repository root with python-flint, NumPy and a C++17 compiler. The [replay](frontier.log) covers the nearest radius from $2048/4096$ through $2897/4096$. All interval coordinates use denominator $K=4096$. The initial boxes for $(r,w)$ cover $[h/K,1]\times[0,1]$ for nearest lower index $h$. Each radius lower endpoint $l$ costs
$$C(l)=\tfrac14(\arccos l-l\sqrt{1-l^2}),$$
an upper bound for the area removed from the disk by the bisector. Subtract the nearest cost and the remaining sequence costs from $\pi/4$. The baseline rounds down, costs up, in millionths with Arb. The annular extension parameter is zero in this check.

Divide a full turn into $N=1200$ bins. Measure bearings from $q$. Rounding down the angles in bin units gives lower bounds $e_i$ on distance in bins from either end and $d_{ij}$ on consecutive bin differences. These hold after flooring each bearing as well. The comparison with $q$ rounds squared gaps down in units $K^{-2}$ and evaluates angles with Arb. For the other comparisons [frontier.cpp](frontier.cpp) likewise rounds the squared gap down, and compares the resulting rational cosine to lower bounds on cosines from an Arb table scaled by $10^8$. All steps are positive. Integers for geometric products stay below $10^{17}$ in magnitude. For paths the 32-bit bound $2N\max C$ in scaled units is checked, and there are at most 650 classes per call.

For each class $i$ and bin $k$, store two maxima $F_0(i,k)$ and $F_1(i,k)$ of cost of paths ending in $i$ at bin at most $k$, with zero or at most one mark. Permit empty paths. Carry over the previous value or, if $e_i\le k\le N-e_i$, append $i$ to a path ending in any $j$ at bin at most $k-d_{ij}$, decrementing the permitted mark count as needed. Nonpositive bins have value zero. This bounds all actual sequences by induction.

For refinement, suppose some sequence could violate the target. An occurrence of class $i$ at bin $k$ splits it into a prefix and a reversed suffix, counting that occurrence in both. If marked, their total cost less the double-counted cost is bounded above by
$$F_1(i,k)+F_1(i,N-k)-C_i.$$
Otherwise replace one $F_1$ by $F_0$ since at most one part contains a mark. Maximizing over $k$ accounts for either ordering. A class that cannot occur on a violating sequence can be deleted. Split the remaining boxes and repeat. This pruning never needs to upper-bound the cost of nonviolating sequences. If a box collection is too large or refinement fails, split the nearest radius interval instead. Each successful row certifies the target for the entire indicated closed interval.
