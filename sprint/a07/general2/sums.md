# Rounding sums with movable frames

Use the notation of [the near proof](near.md). This page justifies the function `esum` in [short.hpp](short.hpp) and the extra spacing conditions in [the path test](cells.md).

## One shift

For absolute coordinate errors $a_i$, put $M=\max a_i$, $S=\sum a_i$, $Q=\sum a_i^2$. If the projected distance is at most $X$, set $d=1-X^2$. The squared distance to $D_7$ is at least $1+d$, so $Q\ge2M+d$. Suppose $M>0$.

For $d\ge0$ use
$$
 E(X)=
 \begin{cases}
 1+\sqrt{1+7d},&X\le3/5,\\
 1+\sqrt{1+5d},&d\le1/4,\\
 2+2d,&\text{otherwise}.
 \end{cases}
$$
In fact
$$
 S\ge T=\sum_i\min(a_i,7a_i^2/2)\ge E(X).
$$

To see this, $7M^2\ge Q\ge2M$ gives $M\ge2/7$, so $Q\le MT$ and $T\ge 2+d/M\ge2+2d$. It remains to check the sharper formulas with $d>0$. At fixed $T,M$, bound $Q$ by maximizing the sum of $f(z)=\max(z^2,2z/7)$ on seven entries in $[0,M]$ summing to $T$. This applies since $a_i^2=f(\min(a_i,7a_i^2/2))$. By convexity it suffices to fill $k=\lfloor T/M\rfloor$ entries with $M$ and one remainder when positive. Thus
$$
 d\le kM^2+f(T-kM)-2M.
$$
This is again convex in $M$ for fixed $k$, so one can take $M=1/2$ or $T/j$ for some integer $j\le7$, using $T/7\le M\le1/2$.

* At $M=T/j$ we get $d\le jM^2-2M\le j/4-1$. Hence $j\ge5$, and $j=7$ if $d\ge0.64$. The inequality gives $T\ge1+\sqrt{1+jd}$.
* At $M=1/2$ and $0<d\le1/4$ it suffices to consider $T\le5/2$. Then $f(T-2)\ge d$, so $T\ge2+\min(\sqrt d,7d/2)\ge1+\sqrt{1+5d}$. For $d\ge0.64$ we have $T>3$, and $f(T-3)\ge d-1/2\ge0.14$. This gives $T\ge3+\sqrt{d-1/2}\ge1+\sqrt{1+7d}$, where the last comparison follows by squaring and using $1/6\le\sqrt{d-1/2}\le1/2$.

For $d<0$ require $M\ge1/8$. Use
$$
 b=\begin{cases}
 (1+\sqrt{1+7d})/7,&1+7d>1/64,\\
 1/8,&\text{otherwise},
 \end{cases}
 \qquad E(X)=2+d/b .
$$
Here $M\ge b$ follows from $7M^2\ge2M+d$ since in the radical case the smaller root is strictly below $1/8$. Thus $MS\ge Q$ gives $S\ge E(X)$. All evaluations round the lower bound down in squared-length units, using downward square roots and, in the last case, downward rounding of $b$.

## Two O sites

Let two sites of class $O$ have radius upper bounds $X,Y$. Call a site short when its actual radius is below one and otherwise long. Write $c$ for the squared gap between them. We claim
$$
 c\ge \min\left(C,\frac{E(X)+E(Y)-3}{2}\right),\qquad
 C=\begin{cases}
 1,&\text{both short},\\
 1/2,&\text{otherwise}.
 \end{cases}
$$

For two short sites and $c<1$, use the [three-layer averaging proof](../../../geometry/weak-triples.md). On a shared coordinate the summand of $T$ is at most the ordinary circle distance. On each varying coordinate its mean is at most $1/4$, since it is at most twice the weight there. Thus the three pairwise averaged $T$ sums are together at most seven, by exactly the shared-axis count of that proof. These sums are at least $E(X),E(Y),4-2c$, since all gaps are strictly below one, so $M>0$ for every representative. This proves the claim here.

Otherwise suppose $c<1/2$. The two sites have the same translation lattice by [the orientation argument](../../a01/general.md). Use their common frame and choose a representative of $p$ with $M\ge1/8$ relative to each long site, allowing closure. We justify this choice below. Short sites automatically have $M>0$. Now use ordinary sums $S$ in this frame. As before the three sums are together at most seven and respectively at least $E(X),E(Y),4-2c$, proving the result.

If $p$ has this same lattice, the choice is automatic since its frame differs only by a signed permutation and the long sites are of class $O$. Otherwise consider the nontrivial closure of the lattice at $p$ modulo the integer grid in the common frame. The possible representatives modulo that grid form a translate of this subgroup. When some coordinate varies over a subgroup of order $k\ge3$ or a full circle, each bad event $M<1/8$ has Haar probability strictly below $1/2$, using $\lceil k/4\rceil/k$ or $1/4$ respectively. This leaves a simultaneous good representative. If all varying coordinates have order two, a bad event contains at most one element of the translate. Thus only a subgroup of order two could cause difficulty. Its generator has exactly four half entries modulo one, since a lattice vector representing it has integer squared norm. There are then three fixed axes. If both bad events are nonempty the two long sites have mutual rounding errors below $1/4$ on those three axes. Their squared internal gap is at most
$$
 1-2M+4M^2+3/16\le 1+3/16
$$
using the maximum mutual error $M\in[0,1/2]$. This contradicts $c<1/2$ and proves the simultaneous choice.

## Two strengthened gap bounds

For two short radii the [sharper moment](../triangle.md#the-sharp-disk-threshold-for-three-gaps-below-one) gives
$$
 c\ge \min(1,Z/2,Z-\max(X^2,Y^2)),\qquad Z=7/2-X^2-Y^2 .
$$
Indeed when $c<1$ we have $c+\max(c,X^2,Y^2)\ge Z$.

For all pairs of $O$ sites put $z=\max(0,4-E(X)-E(Y))$. Then
$$
 c\ge \min((8-(2+z)^2)/7,1/2-z^2).
$$
It suffices to treat $c<1/2$. In the shared frame as above, even for two short sites, the **ordinary** sum $S$ of the direct difference is at most $7-E(X)-E(Y)\le3+z$. Repeat the one-shift argument with ordinary $S$ in place of $T$, so the convex summand is simply $f(s)=s^2$. For $d=1-c>1/2$ the endpoint $M=S/j$ forces $j=7$ and $S\ge1+\sqrt{8-7c}$. The endpoint $M=1/2$ forces $S\ge3+\sqrt{1/2-c}$ since the first six coordinates each contribute at most $1/4$. Rearrangement gives the claim in either case.
