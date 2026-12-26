# A uniform upper bound for complete planar D7 layers in 9D

At separation $\sqrt2$ take complete $D_7$ layers over the plane with independent rotations and arbitrary shifts. Every ordinary projected Voronoi cell truncated at radius $\sqrt{17}/8$ has area at least $12/25$. Consequently the upper number density is at most $25/24$ by covolume two and the [cube count](../a01/README.md). This improves [the earlier angular estimate](../a01/general.md). The sharp goal of one remains open.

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
These follow from [the three-layer sum](../../geometry/weak-triples.md) and the consequence $2T+c_{\max}\ge6$ of [the sharper moment](triangle.md), since the unknown squared gap or the larger radius square is maximal. Use also $8/9$ if $Z<8/9$ by [the exact diameter](triangle.md). Finally use $2-(b+b')^2$ whenever
$$\min(X,Y)\le1/2\quad\text{or}\quad \min(b,b')^2<1/8.$$
The radius test is strict in effect as all positive radius upper endpoints are dyadic. In either case one neighbor has the common translation lattice, so its points realize all translations by $D_7$. The two odd approximations differ by a vector of $D_7$, giving the bound by the triangle inequality, also for the other representative taken in the closure.

Use the maximum of applicable bounds as $d$ and the angle $\arccos((X+Y-d)/(2xy))$ as a lower bound. If $d>(x+y)^2$ one may conservatively use $\pi$. The comparison with $q$ uses $u,x$ and the preceding bound for $2-D$. Increasing radii to upper endpoints is valid. For the latter comparison the distance bound is at least one. For the former, along the increase the maximum of the bounds decreases weakly and is at least $|X-Y|$ at every step. Indeed if $X+Y\le3/2$ the first bound is one, otherwise both squares exceed $1/2$ and that bound is at least $1/2$. Thus the cosine is nondecreasing by differentiation on each branch, with only upward jumps.

For a sharper exclusion of nonconsecutive neighbors use $K=4096$, $H=2896/K<1/\sqrt2$. For the neighbors of radius below one other than the chosen nearest, take the minimum of $\sqrt{r^2+w^2}$, capped at $H$ and taken as $H$ for an empty list. Suppose it belongs to a closed interval $[P,Q_*]\subset[0,H]$. Every neighbor on that list has $\sqrt{r^2+w^2}\ge P$, and at most one has value below $2H-Q_*$. Indeed if any value is below this cutoff and the minimum is below $H$, its minimizer has the common translation lattice by radius. The inequality $(x+y)^2+(b+b')^2\ge2$ for actual radii and norms then forces every other value above $2H-Q_*$ by the triangle inequality. If the capped minimum is $H$ the assertion is automatic. Each value thus lies either below or at $Q_*$ or at least at $2H-Q_*$. Reject boxes disjoint from these ranges. Mark any whose upper endpoints give $\sqrt{x^2+b^2}<2H-Q_*$.

## Additional area outside the central disk

Inside radius $1/2$, subtract the individual cap costs $C$ given below. For a small nearest radius we also keep an annulus. At test radius $\sqrt{s}/2$ with $1<s\le17/16$, put
$$
 \alpha=\arccos(1/\sqrt{s}),\quad A=\arccos(4/\sqrt{17}),\quad
 \beta=1-\alpha/A,\quad \phi_l=\arccos(l/\sqrt{s}).
$$
The shadow of a neighbor of radius at least $l$ on this test circle has half-width at most $\phi_l$ when $l\le\sqrt{s}$. Ignore all neighbors beyond $\sqrt{s}$.

For each neighbor with actual radius below one and lower endpoint $l$, apply one of two charges. The first is $\beta(\phi_l+\alpha)$. For $l\ge15/16$ we may instead use $\phi_l-\alpha$. Then the unremoved angular width is at least twice $\beta\pi$ minus twice the sum of charges.

Indeed, remove first the shadows charged by the first rule. For $k$ such shadows the remaining intervals have total length at least $2\pi-2\sum\phi_l$ and number at most $k$, since the nearest neighbor always uses this rule. All remaining neighbors, including those of radius at least one, have radii in $[15/16,\sqrt{17}/4]$. Their bearings have spacing at least $2A$ since their mutual distances are at least $1/2$ and the cosine bound is increasing in both radii on this range. Give each a provisional shadow of half-width $\alpha$. Inside a remaining interval of length $L$, if $n\ge1$ provisional shadows meet it the covered length is at most
$$
 \min(2n\alpha,L-2(n-1)(A-\alpha))\le (1-\beta)L+2\beta\alpha
$$
by spacing, taking a convex combination. The bound also holds when $n=0$. Thus the remaining width is at least $\beta(L-2\alpha)$. Finally extending each second-rule shadow beyond half-width $\alpha$ costs at most $2(\phi_l-\alpha)$ on the whole circle. This proves the claimed width bound.

Use $M=96$ and $t$ equal steps of size $1/(16M)$ in $s$ starting at one. On each step use $\alpha,\beta$ at its right endpoint for the provisional shadows and first charges, and $\phi_l$ there as well. This works throughout the step because the shadows only grow. In the second charge one can use the left endpoint as an upper bound because $\phi_l-\alpha$ decreases in $s$. Use whichever permitted charge gives the smaller upper bound separately for each neighbor and step. To obtain area, multiply the angular width by $ds/8$. Thus each step adds $\beta\pi/(64M)$ to the baseline and the corresponding charges divided by $64M$ to the costs.

## Replay

Run `venv/bin/python sprint/a07/frontier.py` from the repository root with python-flint, NumPy and a C++17 compiler. The [replay](frontier.log) covers the nearest radius from $2048/4096$ through $2897/4096$. All interval coordinates use denominator $K=4096$. The initial boxes for $(r,w)$ cover $[h/K,1]\times[0,1]$ for nearest lower index $h$. Each radius lower endpoint $l$ costs
$$C(l)=\tfrac14(\arccos l-l\sqrt{1-l^2}),$$
an upper bound for the area removed from the disk by the bisector. Subtract the nearest cost and the remaining sequence costs from $\pi/4$. The baseline rounds down, costs up, in millionths with Arb. The annular parameter $t$ is 54 when the initial nearest lower index is below 2144 and zero otherwise.

Divide a full turn into $N=1800$ bins. Measure bearings from $q$. Rounding down the angles in bin units gives lower bounds $e_i$ on distance in bins from either end and $d_{ij}$ on consecutive bin differences. These hold after flooring each bearing as well. The comparison with $q$ rounds squared gaps down in units $K^{-2}$ and evaluates angles with Arb. For the other comparisons [frontier.cpp](frontier.cpp) likewise rounds the squared gap down, and compares the resulting rational cosine to lower bounds on cosines from an Arb table scaled by $10^8$. All steps are positive. Integers for geometric products stay below $10^{17}$ in magnitude. For paths the 32-bit bound $2N\max C$ in scaled units is checked, and there are at most 1800 classes per call.

For each class $i$ and bin $k$, store two maxima $F_0(i,k)$ and $F_1(i,k)$ of cost of paths ending in $i$ at bin at most $k$, with zero or at most one mark. Permit empty paths. Carry over the previous value or, if $e_i\le k\le N-e_i$, append $i$ to a path ending in any $j$ at bin at most $k-d_{ij}$, decrementing the permitted mark count as needed. Nonpositive bins have value zero. This bounds all actual sequences by induction.

For refinement, suppose some sequence could violate the target. An occurrence of class $i$ at bin $k$ splits it into a prefix and a reversed suffix, counting that occurrence in both. If marked, their total cost less the double-counted cost is bounded above by
$$F_1(i,k)+F_1(i,N-k)-C_i.$$
Otherwise replace one $F_1$ by $F_0$ since at most one part contains a mark. Maximizing over $k$ accounts for either ordering. A class that cannot occur on a violating sequence can be deleted. Split the remaining boxes and repeat. This pruning never needs to upper-bound the cost of nonviolating sequences. The script also splits the nearest radius interval and the interval for the capped minimum. Pruned classes remain unnecessary in every subinterval because any actual violating sequence there would already have been possible in its parent. Each successful row certifies the target for the entire indicated closed interval.

## Second arithmetic and path check

Run `venv/bin/python sprint/a07/audit.py` from the repository root for the [second replay](audit.log). This retains the Python interval splitting and pruning driver but replaces both the directed arithmetic and the path solver. It also omits the two new triple inequalities, so the endpoint can be checked using just the older $5/2$ moment, the orientation test and the estimates here.

* The [arithmetic](audit.py) uses integers scaled by $10^{20}$ with outward division and integer square roots. Evaluate $\arccos y=2\arctan\sqrt{(1-y)/(1+y)}$ on nonnegative cosines using the alternating arctangent series through terms of degrees 63 and 65 for lower and upper enclosures. For $\pi$ use Machin's identity $16\arctan(1/5)-4\arctan(1/239)$. At interior cosine table indices take the upper angle, verified below $\pi$, and the rational cosine series through degree 26 ending in a negative term, giving a lower bound. Endpoint comparisons with the nearest neighbor use the same table and rational squared gaps. The baseline uses lower enclosures for $\pi,\beta$. Each of the two charges uses upper enclosures with subtraction of lower enclosures where needed, before taking the minimum.
* The [second path solver](audit.cpp) tracks paths with exactly zero or exactly one mark. Start each class at its first permitted bin. Whenever the best value ending in a given class with a given mark count increases, schedule its continuations to each allowed next class at the earliest permitted bin. A dominated value needs no continuation because an earlier path of at least the same cost and identical terminal class and mark count can wait until the same next bin. Taking running maxima gives the prefix bounds used in the original pruning rule.
