# Sharp nine-dimensional bound for arbitrary D8 shifts over a line

Normalize center separation to $\sqrt2$. Take any packing in $\mathbb R\times\mathbb R^8$ invariant under $D_8$ in the second factor. The occupied positions in the projected line can carry more than one fiber, so count them with one occurrence per fiber coset.

**Theorem.** Every interval of length strictly less than one contains at most two projected occurrences. The upper number density of the packing in nine dimensions is at most one, the number density of $\Lambda_9$, and this bound is attained. Periodic equality configurations have the line and shift structure below. The theorem allows arbitrary shifts in $\mathbb R^8/D_8$, extending the four-shift case of [Salmon, §3.2](https://arxiv.org/abs/2607.25254).

## A torus inequality for triples

For a shift difference $t$ let $d(t)$ be its distance to zero in $\mathbb R^8/D_8$, and let $S(t)$ be the sum of its eight coordinatewise distances to the nearest integer. If $d(t)^2>1$, then

$$S(t)\ge2d(t)^2.$$

Indeed, let $a_i$ be the coordinatewise residual magnitudes and $m=\max_i a_i\le1/2$. When the nearest integer rounding has even coordinate sum, $d(t)^2=\sum_i a_i^2\le S(t)/2$. When it is odd, $d(t)^2=1-2m+\sum_i a_i^2\le1+m(S(t)-2)$. In the latter case $d(t)^2>1$ implies $S(t)>2$, so using $m\le1/2$ gives the same inequality. This argument also shows that $S(t)<2$ and $d(t)^2\ge1$ together force $t$ to be the odd integer class $h$, because the bound is strict when $m>0$.

For any triple of torus shifts $\tau_1,\tau_2,\tau_3$,

$$S(\tau_1-\tau_2)+S(\tau_2-\tau_3)+S(\tau_1-\tau_3)\le8.$$

In each coordinate the three circular pair distances sum to at most one. For example, take the three successive arcs around the unit circle. Each pair's circular distance is no greater than the length of its corresponding arc, and the arcs sum to one.

Suppose three projected occurrences in increasing order have gaps $a,b\ge0$ with $a+b<1$. Each pair requires $d(\tau_i-\tau_j)^2\ge2-g^2>1$, with $g=a,b,a+b$. Thus their three $S$ values sum to at least $12-2[a^2+b^2+(a+b)^2]$. This is strictly greater than eight because $a^2+b^2+(a+b)^2\le2(a+b)^2<2$, a contradiction.

This triple bound yields a uniform upper projected number density of two by covering intervals with subintervals of length approaching one from below. Each fiber has covolume two and the cube counts have uniformly controlled boundary errors for all translates. Tiling the full space by aligned cubes and then using balls of increasing radius gives upper nine-dimensional number density one.

## Attainment and periodic equality

Write $w=(1/2,\ldots,1/2)$ and $h=(1,0,\ldots,0)$ in the fiber torus. The cosets differing by $w$ merge at a base site into a translate of $E_8=D_8\cup(D_8+w)$. Take these merged fibers at the integer base sites, alternating their common offsets between zero and $h$. Adjacent merged fibers have internal distance one, since $d(h)^2=1$ and $d(h+w)^2=2$. This gives the claimed center density and exhibits a laminated packing.

For periodic equality, the projected occurrences have a positive period, since the rank-nine period lattice has a nonzero projection and each bounded interval contains finitely many occurrences. Its density must be two. If $x_i$ are the projected occurrences in nondecreasing order with repetitions and $x_{i+N}=x_i+P$ for a period $P$, then $x_{i+2}-x_i\ge1$ by the interval bound, and summing over one period gives $2P$. Equality of density gives $N=2P$, so every two-step span equals one. Up to planar translation the occurrences are at $k,k+s$ for integers $k$ and some $s\in[0,1)$.

If $s=0$, each site carries two cosets at squared internal distance two. By coordinatewise rounding, the only such offsets in the $D_8$ torus are the two half-integer classes $w,w+h$. Each bundle is therefore a translate of an $E_8$ lattice sharing the indicated $D_8$ periods, with one of two possible orientations. For successive bundles it suffices and is necessary that their internal distance be at least one. All other bundles are already separated by their projected positions.

If $0<s<1$, the shifts two occurrences apart must always differ by $h$. In fact, for the two neighboring pairs in a triple the preceding estimates give a sum of $S$ values of at least $8-2(s^2+(1-s)^2)>6$. The last shift difference thus has $S<2$ and requires $d^2\ge1$ since its projected span is one. This forces the class $h$ by the torus inequality. Consequently, after translating all fiber shifts together, the shifts at the base sites $k,k+s$ are $kh,t+kh$ for an arbitrary $t$ satisfying

$$d(t)^2\ge2-s^2,\qquad d(t+h)^2\ge2-(1-s)^2.$$

Conversely these two inequalities ensure a packing. Pairs from one of the two integer translates of base positions have shift difference $h$ at one-step separation and are already far enough when steps are larger. For a cross pair, the shift difference is $t$ or $t+h$ depending on the parity of the integer component of the projected difference. In each parity the tightest condition occurs at the smaller projected separation $s$ or $1-s$, respectively. This gives a continuous family of sharp configurations. For instance, for $s=1/2$ the shifts with all coordinates equal to $12/25$ have $d(t)^2\ge8(12/25)^2>7/4$ and $d(t+h)^2\ge8(12/25)^2>7/4$.

## Exact bounds for D9, D10 and D11 fibers over a line

The same argument gives the sharp upper number density

$$\frac{2}{\sqrt{12-j}}$$

for packings in dimension $j+1$ with fixed $D_j$ periods in a fiber of codimension one, for $j=9,10,11$. The shifts in these theorems are unrestricted. For example, the sharp ten-dimensional value in this family is $2/\sqrt3$, without the doubling restriction used in the [planar D8 argument](d8-doubled-planar-fibers.md).

Put $L_j=\sqrt{12-j}/2<1$. If three occurrences have successive gaps $a,b\ge0$ and $a+b<L_j$, the same argument gives

$$12-2[a^2+b^2+(a+b)^2]>12-4L_j^2=j,$$

contradicting the $j$-coordinate torus inequality. Thus the projected density is at most $2/L_j$, and fiber covolume two gives the claimed full density.

For sharpness let $t$ have half-integer entries $1/2$ in the first eight coordinates and zero in the others. Let $s$ have entries $1/2$ in the first four and last $j-8$ coordinates, and zero otherwise. Use the projected lattice $L_j\mathbb Z$. At $kL_j$ place the two cosets with shifts $ks,ks+t$. At one position the two shifts are at squared torus distance two. Adjacent projected positions have internal differences $s,s\pm t$, each with exactly $j-4$ half-integer coordinates modulo integers, so their squared torus distances are $(j-4)/4$ regardless of rounding parity. Adding $L_j^2=(12-j)/4$ gives squared center separation two. When $j\le10$, projected positions two or more steps apart are already at distance at least $\sqrt2$. For $j=11$, the only additional check is for two steps, where the base separation is one. Here $2s$ is the odd integer class, and $2s\pm t$ have eight half-integer coordinates. Their squared internal distances are therefore at least one. Three or more steps already separate in the base. The construction is an additive lattice since $2t\in D_j$.

For periodic equality the interval-counting argument forces every two-step span to equal $L_j$. At that span, equality in the torus estimate requires $a^2+b^2+(a+b)^2=2L_j^2$, hence $ab=0$. Thus the projected configuration is doubled at every point of an equally spaced grid of step $L_j$. Moreover, in any triple spanning $L_j$ every pair realizes the corresponding squared torus lower bound and has $S(t)=2d(t)^2$ with $d(t)^2>1$. Equality in the rounding estimate forces the largest residual to be $1/2$ and every residual to be zero or $1/2$. Consequently within-position differences have eight half-integer coordinates and cross differences between adjacent sites have $j-4$ half-integer coordinates. All the within-position differences have the same coordinate support: if two consecutive supports are $A,A'$ of size eight and the cross difference has support $B$ of size $j-4$, then $B$ must contain the complement of both $A$ and $A'$ to keep $|B\mathbin{\triangle}A|=|B\mathbin{\triangle} A'|=j-4$. In that case $A\mathbin{\triangle} A'$ is contained in $B$. The fourth cross difference has support $B\mathbin{\triangle}A\mathbin{\triangle} A'$, of the same size $j-4$, so $A\mathbin{\triangle} A'$ must be empty. This gives the common support throughout the projected grid.
