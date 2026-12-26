# Four arbitrary checkerboard translates cover in dimension 13

**Theorem.** A packing union of four disjoint translates of $D_{13}$ at minimum separation $\sqrt2$ has squared covering radius at most $7/4$. The shifts are completely arbitrary. The bound is attained.

In particular, at each height over a line take four such translates in a common frame for that height. All orientations and translations may vary between heights. Every other layer must be at least $1/2$ away from such a height, and the sharp upper number density when all heights carry these bundles is four. Indeed each height contributes density two, and the [attaining example](../../geometry/unions.md) has spacing $1/2$. This also proves sharpness of the covering radius. This removes the shift restrictions in the [earlier maximal-bundle result](../../local/maximal-checkerboard-bundles.md).

The finite step below is an integer check of a rounding rule for five points on one circle. Run [check_cover13.py](check_cover13.py) using Python's standard library.

## Circle costs and their loss

Suppose there is a point farther than $\sqrt{7/4}$ from all four copies. Label it 0, and the four shifts 1 to 4. In one coordinate, double their phases and work on a circle of circumference two. For a pair $e$ write $u_e\in[0,1]$ for the circular distance. For a single pair over all coordinates put $Q=\sum_h u_h^2$, $m=\max_h u_h$. If $D$ is the squared distance modulo $D_{13}$, parity correction gives
$$
 7\le 4D\le Q+4(1-m).
$$
Thus $Q\ge3+4m$. Writing $w(u)=7u^2/(3+4u)$ we obtain
$$
 4D\le\sum_h w(u_h),
$$
since $\sum_h(w(u_h)-u_h^2)\ge 4(1-m)Q/(3+4m)$. The ten pairs require total cost **strictly greater than 76**, from six internal pairs of cost at least eight and four point-to-copy pairs of cost greater than seven.

In a single coordinate, $w(u)\le u$ and $\sum_e u_e\le6$ by random semicircle cuts. We need the following refinement for any distinguished pair of distance $t$:
$$
 6-\sum_e w(u_e)\ge 2(1-w(t)-w(1-t))
 =\psi(t):=\frac{60t(1-t)}{21+16t(1-t)}. \tag{1}
$$
Fix this pair and maximize over the other three phases. The domain can be split into polytopes on which all circular distances are affine by cutting whenever a difference is integral, with the first fixed phase at zero and representatives in $[0,2]$. As $w$ is convex a maximum occurs at a vertex. There each phase agrees with one of the two fixed phases modulo one. Otherwise every phase in one unfixed class modulo one could move by a small amount together in either direction, leaving the active constraints unchanged.

Thus the five phases occupy two antipodal pairs of positions, allowing coincidences. Each of the two groups has at least one member. Write $a=w(t), b=w(1-t)$, so $a,b\ge0$ and $a+b\le1$. For any assignment to the two groups the total cost is affine in $a,b$ and at most $4+2a+2b$. Indeed at $(0,0)$ only within-group cuts count, with total at most four for group sizes $1+4$ or $2+3$. At $(1,0)$ or $(0,1)$ the entire cost is a cut on five points and at most six. This proves (1).

Summing coordinate losses gives less than two. In particular for each pair,
$$
 \sum_h\psi(u_h)<2,\qquad m>0.89. \tag{2}
$$
For the latter claim, $\psi(u)/u^2$ decreases for $0<u\le1$ by differentiation, and if $m\le0.89$ the lower bound $(3+4m)\psi(m)/m^2$ on the sum exceeds two. To see the monotonicity of this lower bound, write it as
$60(1-m)(3+4m)/(m(3+4m)(7-4m))=60(1-m)/(m(7-4m))$.

## A sharper cost once losses are small

Define $f$ by linear interpolation at $t=k/10$ with successive values
$$
 (0,1,4,9,16,25,36,49,69,91,100)/100.
$$
This has $t^2\le f(t)\le t$. We claim that for $0\le t\le m$ with $m$ as in (2),
$$
 f(t)-t^2\ge(1-m)(t^2-5\psi(t)/4). \tag{3}
$$
For $t\le0.7$ the bracket is nonpositive by the monotone ratio above. For $0.7\le t\le0.8$, $\psi(t)\ge0.4$, so the bracket is at most $1.5(t-0.7)$ by the secant bound on $t^2$. The left side is at least $0.5(t-0.7)$. For $0.8\le t\le0.9$, $\psi(t)\ge0.24$, the bracket is at most $0.34+1.7(t-0.8)$ and the left side is at least $0.05+0.5(t-0.8)$. Both estimates suffice since $1-m<0.11$. On $[0.9,1]$ the left side is at least $1-t\ge1-m$ and the bracket is at most one.

By (2) we have $Q-(5/4)\sum_h\psi(u_h)>3+4(0.89)-2.5>4$. Thus summing (3) gives $\sum_h f(u_h)\ge Q+4(1-m)\ge4D$ for each pair. The ten pairs still require total cost strictly greater than 76.

## Rounding a column

For five circular phases set $q_e=f(u_e)$ and $L=6-\sum_e q_e\ge0$. There is a cut of the five labels into two and three with separating indicators $c_e$ satisfying
$$
 q_e-c_e\le L/2\qquad\text{for every pair }e, \tag{4}
$$
and
$$
 \sum_{e\in T}q_e\le\sum_{e\in T} c_e \tag{5}
$$
for every $T$ obtained by dropping **one edge** or **one vertex** from the complete graph. For the full graph the latter is automatic.

Here is the finite verification. Rotate and sort the phases as $0,x_1,\ldots,x_4$ and multiply coordinates by ten. Triangulate $0\le x_1\le\cdots\le x_4\le20$ by the unit grid, ordering fractional parts within each unit cube. The resulting simplices have vertices given by a sorted integral lower corner and then four individual unit steps in any order preserving sortedness. This covers the region since increasing in order of decreasing fractional parts gives such a chain, resolving ties to preserve sortedness. On every simplex the difference of any two coordinates stays between consecutive integers, so $q_e$ and $L$ are affine. It suffices that at least one cut satisfy (4) and (5) at all five vertices simultaneously. The [checker](check_cover13.py) stores a ten-bit mask of acceptable cuts for each of the 10,626 vertices and tests nonempty intersection on all 160,000 simplices, with costs in integer hundredths.

## Contradiction

Round all 13 columns by (4)–(5). This gives five words with Hamming distances $H_e=\sum_h c_{e,h}$ of total 78. As the sum of the $L$ is less than two, (4) gives $\sum_h q_{e,h}<H_e+1$. Thus each internal $H_e$ is at least eight and each external one at least seven. These minima sum to 76.

Every excess over the minimum is even. Indeed the parity of the excess is the cut recorded by the word parities after flipping label 0's parity. A nontrivial cut would have at least four edges against a total excess of only two. Thus exactly one edge exceeds its minimum by two. If the edge is internal drop this edge. If it is external drop its nonzero endpoint. The remaining graph $T$ still has external edges, and each remaining $H_e$ equals its minimum. But $\sum_h q_{e,h}$ is at least this minimum on every internal edge and strictly greater on every external edge. This contradicts (5) summed over coordinates, completing the proof.
