# A criterion excluding only short odd-rounding displacements

**Theorem.** Take complete parallel $D_7$ layers in a common frame with separation $\sqrt2$, and write $S_{qr}$ for the sum of absolute coordinate rounding errors of two shifts. For a projected pair $q,r$ suppose there is some third projected site $p$ with $|p-q|,|p-r|<1$. Require
$$
 S_{qr}\ge1/5\qquad\text{or}\qquad |q-r|^2\ge6/5.
$$
Then the upper number density is at most one. In particular there is **no restriction whatsoever for $S_{qr}\ge1/5$**, and the second alternative is automatic for $S_{qr}<1/5$ if the nearest integer vector has even sum. Indeed the squared internal distance is then at most $S_{qr}^2<1/25$.

We prove that each ordinary projected Voronoi cell in its disk of radius $1/2$ has area at least $1/2$. This method builds on the [odd-coset angular estimates](../../../a07/general2/far.md) and [opposite-shift geometry](../../../a07/general2/near.md). A new joint search over small sets of neighbors uses their common parity with respect to the opposite class. The ordinary cells are disjoint apart from ties. Counting in enlarged squares and using the [window argument](../../../a01/README.md) gives the result.

## One neighbor

Fix a projected site $p$ with zero shift, and consider its projected neighbors at distances $x<1$. The covering radius of $D_7$ gives $x\ge1/2$. A neighbor at distance $x$ cuts from the radius-$1/2$ disk a cap of area
$$
 C(x)=\frac{\arccos x-x\sqrt{1-x^2}}4.
$$
It suffices to show their sum is at most $\pi/4-1/2$.

Let $a_i$ be the seven absolute errors upon rounding the shift of this neighbor to integers, $M=\max a_i$, $S=\sum a_i$. Squared internal distance is at least $2-x^2>1$ and at most $1+(S-2)M$. Thus $S\ge4-2x^2$. Round instead to the opposite shift class $\mathbf1/2+\mathbb Z^7$, choosing either representative in ties. Write $e_i=1/2-a_i$, $E=\sum e_i$, $w=(\sum e_i^2)^{1/2}$ and $m=\min e_i$. With $v=x^2-1/4$ this gives
$$
 E\le2v,\qquad v\ge E-w^2-2m.
$$
For $v\le1/4$ we have $E\le1/2$. Maximizing the sum of squares subject to this sum and minimum gives $w^2\le(E-6m)^2+6m^2$. As the upper bound plus $2m$ is convex in $m$, evaluating at zero and $E/7$ gives
$$
 v\ge\min(E-E^2,5E/7-E^2/7).
$$
The two functions increase on $[0,1/2]$ and cross at $E=1/5$. Consequently use the nondecreasing upper bound
$$
 H(x)=\begin{cases}
 (5-\sqrt{25-28v})/2 & v\le2/9,\\
 1/2-\sqrt{1/4-v}& 2/9<v\le1/4,\\
 2v& v>1/4 .
 \end{cases}
$$
Also $E-2m\ge w$ by subtracting $m$ from each entry and using $\sqrt7\le5$. Hence for $v\le1/4$ use $w\le1/2-\sqrt{1/4-v}$. For larger $v$ use $w^2\le n/4+(H(x)-n/2)^2$ with $n=\lfloor2H(x)\rfloor$ by maximizing the convex sum with each entry at most $1/2$. Denote this nondecreasing upper bound on $w$ by $W(x)$.

## Angular constraints

Take two neighbors $q,r$ at distances $x,y$ and put $u=H(x)+H(y)$, $s=1/5$. Their rounding sum to one another is at most $u$ since both were compared with the same opposite class. A lower bound on $|q-r|^2$ is
$$
 h(x,y)=\begin{cases}
 6/5 &u<s,\\
 1+\min(s(2-s),u(2-u))/7 &s\le u\le2,\\
 2-u/2 &u>2 .
 \end{cases}
$$
For the middle case, if the actual rounding sum $S_{qr}$ lies in $[s,u]$, the largest rounding error is at least $S_{qr}/7$. Use the internal upper bound $1-(2-S_{qr})M$ with that largest error $M$ and minimize the concave product on $[s,u]$. If $S_{qr}<s$, the assumed gap suffices. For the last case the usual internal upper bound is at most $u/2$. In addition, the integer parts of our two rounded opposite representatives have parities. For **equal** parities their difference belongs to $D_7$, giving the further lower bound
$$
 2-(W(x)+W(y))^2.
$$

Convert the larger applicable lower bound $h$ into an angular separation
$$
 G(x,y,h)=\arccos\frac{x^2+y^2-h}{2xy},
$$
where $x,y$ are lengths. Reject the pair if $h>(x+y)^2$. Using upper endpoints for $x,y$ is valid with the lower bound recomputed there. Indeed the bound is nonincreasing in both arguments and is always at least $\min(1,5/2-x^2-y^2)\ge|x^2-y^2|$. Thus the cosine is nondecreasing on increasing either radius, by differentiation on each smooth piece and the direction of the jumps.

All angular separations are at least $G(1,1,1/2)>2\pi/9$, so there are at most eight neighbors. At most one distance is at most $3/5$, since $2H(3/5)<1/3$ forces the squared gap at least $6/5>(6/5)^2$. Two or fewer neighbors suffice by $C(1/2)+C(3/5)<\pi/4-1/2$.

## Improving the angular bounds

In the cases of three and four neighbors, use the following iteration. Given lower bounds $A_{ij}$ for the smaller angles between all pairs of neighbor bearings, an upper bound on the angle between $i,j$ is
$$
 \omega_{ij}=\min(\pi,2\pi-\max_{k\ne i,j}(A_{ik}+A_{jk})).
$$
The three smaller angles on any three bearings sum to at most $2\pi$. For upper radius bounds $x,y$ on $i,j$, a squared gap upper bound is therefore
$$
 c=\max(1,x^2+y^2-2xy\cos\omega_{ij}).
$$
Use convexity in each radius on the rectangle starting at zero to see this.

Let $b_{ij}$ be an upper bound on the distance from their internal difference to the odd integer coset. Use two as a trivial bound by rounding with a possible parity correction. When $0<u<2$, $c<2$ improve it by
$$
 b_{ij}^2=
 \begin{cases}
 \min(uz,7z^2),\quad z=(c-1)/(2-u) & c<2-u/2,\\
 1-(2-u)(2-c)/u & c\ge2-u/2 .
 \end{cases}
$$
Indeed when correcting parity is necessary to reach $D_7$, its squared distance is at most $1-(2-u)M$ and at least $2-c$, so $M\le z$. The squared odd-coset distance is then at most both $uM$ and $7M^2$, and always at most $u/2$. When nearest rounding reaches $D_7$, its squared distance $Q$ is at least $2-c$ and at most $uM$, forcing the second branch. The odd-coset square is at most $1-(2-u)Q/u$. The second branch also covers parity correction because it is at least $u/2$.

For a third site $k$, subtracting the two odd approximations gives a new lower bound on the squared planar gap of $i,j$ of
$$
 2-(b_{ik}+b_{kj})^2.
$$
Only values at least one are used. Thus the trivial bound for either comparison always disables the improvement. Convert the resulting lower bounds back into angles and iterate. No convergence assumption is needed.

For a fixed cyclic order strengthen this iteration as follows. Keep lower bounds $B_{ij}$ for the directed arcs $i$ to $j$, initially $A_{ij}$ in both directions. For distinct $i,j,k$, update
$$
 B_{ij}\gets\max(B_{ij},B_{ik}+B_{kj}-t),
$$
with $t=0$ if $k$ lies on the directed arc $i$ to $j$ and $t=2\pi$ otherwise. Reject if $B_{ij}+B_{ji}>2\pi$. Then $\omega_{ij}=\min(\pi,2\pi-\max(B_{ij},B_{ji}))$ is a valid smaller-angle upper bound. Any new smaller-angle lower bound from the odd approximations applies in both directions. This procedure can be stopped after any number of steps. Reflections preserve every comparison so only one orientation needs checking.

## Finite proof

Run `venv/bin/python -B sprint/a46/continuous/caps/check.py` at repository root with assertions and python-flint. See [check.py](check.py) and [the numerical log](check.log). The calculations use exact rational operations with directed enclosures of square roots and trigonometric functions by Arb at 100 bits. Each transcendental bound is replaced by the appropriate rational endpoint.

The checker recursively covers nondecreasing lists of two to eight neighbor radii in $[1/2,1]$. It discards a box when the cap sum at lower radii is small enough. Otherwise use upper radii to test the angular constraints. Reject if a gap is impossible. With three or more neighbors reject if even the two smallest angular costs at each vertex sum over all vertices to more than $4\pi$. Also enumerate possible cyclic orders up to rotation and reversal. If none has total successive angular lower bounds at most $2\pi$ the box is impossible.

If necessary repeat with every parity assignment up to a global flip on up to the first five neighbors of radius upper bound at most $0.9$. Unused parities can only weaken the test. The additional angular improvement for three and four neighbors uses at most ten rounds at a time and ignores improvements below $10^{-7}$. Unresolved boxes split at the integer midpoint in units $1/4096$ on an interval maximizing its squared width times the distance of its lower endpoint from one. Propagate the split to the earlier upper or later lower endpoints by the sorting order. A failure to find an interior splitting point stops the proof by assertion. All branches close.
