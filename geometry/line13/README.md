# Sharp packing bound for independently rotated D12 layers in dimension 13

**Theorem.** At separation $\sqrt2$, take disjoint layers in $\mathbb R\times\mathbb R^{12}$, each a full isometric copy of $D_{12}$ in a hyperplane of constant first coordinate. All orientations and translations inside those hyperplanes are independent. The maximum upper number density is $2\sqrt2$, equivalent to center density $1/32$. If the multiset of heights is periodic, equality forces four layers at every height of a grid of spacing $1/\sqrt2$.

This class excludes the [known unrestricted construction](https://cohn.mit.edu/sphere-packing/) of center density $9/256$. The proof proceeds in two independent steps. A five-layer inequality bounds a sum of ten squared distances. An exact finite certificate converts those overlapping inequalities into a sharp bound on average spacing.

## 1. Five sets of coordinate axes

For five occurrences let $g_{ij}$ be their projected distances, with repeated positions allowed. We prove
$$
 \sum_{i<j}g_{ij}^2\ge2. \tag{1}
$$
If their span is $s$, the sum is at least $5s^2/2$ by the centroid identity, retaining just the two endpoints in the sum of squared deviations from the mean. Thus we can assume $s^2<4/5$.

Use [the three-layer rounding argument](../rotated-layers.md), with the following variant. At distance squared $D\ge6/5$ from $D_{12}$, let $a_i$ be the coordinatewise distances to the nearest integer and $m=\max a_i$. Set
$$
 w(a)=\frac{6a^2}{1+10a}.
$$
The inequality $D\le1-2m+\sum_i a_i^2$ implies $\sum_i a_i^2\ge1/5+2m$. Thus
$$
 \sum_i (w(a_i)-a_i^2)=\sum_i a_i^2\frac{1-2a_i}{1/5+2a_i}\ge1-2m,
 \qquad D\le\sum_i w(a_i).
$$
We have $w(a)\le a/2$. For the uniform distribution on any translate of a nontrivial closed subgroup of the circle the mean of $w(a)$ is at most $1/8$. The whole circle and even orders follow from the bound $a/2$ by antipodal pairing. For odd order $k$, convexity and monotonicity of $w$ imply that a maximum occurs when the translate includes $1/2$, as in the three-layer proof. At $k=3$ the mean there is $(1/4+2/16)/3=1/8$. For $k\ge5$ the means of $a,a^2$ there are at most $0.26,0.09$ respectively. Use $w(a)\le5a/12+a^2/6$ on $[0,1/2]$ to conclude.

Apply this estimate to each pair of layers, whose internal squared separation is at least $2-g_{ij}^2>6/5$. For a given pair, average the second layer in coordinates of the first over the closure of its translations modulo the unit grid. As in the three-layer proof, each axis shared between these two frames costs at most half the circular distance between their offsets on that axis. Each remaining coordinate costs at most $1/8$. An axis is a line without orientation, so reversing a coordinate does not affect a cost.

Consider each distinct axis present among the five orthonormal frames, and let $m$ now denote its multiplicity. On that axis the sum of all circular pair distances for the $m$ offsets is at most $\lfloor m^2/4\rfloor/2$. In fact a random half-circle cut separates a pair with probability twice its circular distance, and a cut separates at most $\lfloor m^2/4\rfloor$ pairs. Relative to the budget $1/8$ per pair coordinate, the extra cost over the pairs sharing this axis is at most
$$
 \frac14\lfloor m^2/4\rfloor-\frac18{m\choose2}=\frac18\lfloor m/2\rfloor.
$$

**The axis count.** We claim $\sum_{\rm axes}\lfloor m/2\rfloor\le24$. On each axis pair off as many of its layer indices as possible. Let $P_e$ project onto the span of the axes assigned to the pair $e$ of indices. These axes are orthogonal, so the sum of ranks is the desired count. If distinct pairs meet, their ranges are orthogonal, since both sets of axes belong to their common frame and none of these axes was assigned twice at that index. For a fixed $e$ the three pairs disjoint from $e$ meet one another, so their projections sum to at most the identity. With $T=\sum_e P_e$ this gives
$$
 \operatorname{tr}(P_e T)\le 2\operatorname{tr}(P_e),\qquad
 (\operatorname{tr} T)^2\le12\operatorname{tr}(T^2)\le24\operatorname{tr}T.
$$
This proves the claim. In graph terminology the projections form a projective packing of the line graph of $K_5$. See [Quantum Perfect Matchings](https://link.springer.com/article/10.1007/s00023-025-01632-5) for related terminology. The trace bound here is self-contained.

Finally $20-\sum g_{ij}^2\le10\cdot12/8+24/8=18$, proving (1).

## 2. Turning local squared distances into average gaps

Order the layer occurrences by height. There are finitely many over a bounded interval since every layer has a point in a fixed bounded internal ball by the common covering radius. Multiply consecutive height gaps by $\sqrt2$ and cap them at one. For each four consecutive normalized gaps $x=(x_1,x_2,x_3,x_4)$ put
$$
 y_0=0,\qquad y_i=\sum_{j=1}^i x_j,\qquad
 E(x)=\sum_{0\le i<j\le4}(y_i-y_j)^2=5\sum_i y_i^2-\left(\sum_i y_i\right)^2.
$$
Then $E(x)\ge4$. For an uncut window this follows from (1). If some entry equals one, at least four terms are at least one.

**Gap lemma.** There is a bounded continuous function $P$ on the unit three-cube with
$$
 \sum_i x_i-P(x_1,x_2,x_3)+P(x_2,x_3,x_4)\ge1\quad\text{if }E(x)\ge4. \tag{2}
$$
Equality is possible only for a permutation of $(1,0,0,0)$.

Define $P$ on the grid of mesh $1/5$ by [potential.json](potential.json), dividing each entry by 1000. Extend affinely on the simplices in each small cube obtained by ordering the fractional coordinates after multiplication by five. Equivalently, the vertices of each simplex form a chain starting at the lower corner and adding one grid step on a different axis each time. This is compatible across cube faces. The projections of each such four-dimensional simplex into the first or last three coordinates lie in a single three-dimensional simplex, so the left side of (2) is affine on it.

Here is the entire finite argument, implemented in [check.py](check.py). In coordinates multiplied by five the target energy is 100. In units of $1/1000$ write $C$ for the left side of (2).

1. At all $6^4$ grid points of energy at least 100, check $C\ge1000$ and equality only at a permutation of $(5,0,0,0)$.
2. On each simplex edge with one endpoint $v$ of cost below 1000 and the other $w$ of energy above 100, check that the point of cost 1000 has energy **strictly below** 100. The point has numerator $(C(w)-1000)v+(1000-C(v))w$ and denominator $C(w)-C(v)$. The code clears that denominator squared. Since energy is increasing coordinatewise on nonnegative gaps and vertices of a simplex are comparable, $w-v$ has entries zero or one, so this enumerates all needed edges.

Cut each simplex by $C\le1000$. Every vertex of the cut polytope is a retained vertex or an edge intersection. Its energy is at most 100 by the tests, since edges whose endpoints already have energy at most 100 obey the same bound by convexity. Equality can occur only at the four specified grid points. Indeed $E$ is strictly convex, being a sum of squares of linear forms including every individual coordinate square. This proves the gap lemma. The integer checker examines 1,296 grid points and 883 edge crossings. It uses only Python's standard library.

Sum (2) along a finite string. The terms in $P$ telescope, and each normalized gap is counted at most four times. Hence an interval of length $L$ contains at most $4\sqrt2 L+O(1)$ occurrences. The layer covolume is two, so uniform aligned cube counts imply the stated upper number density. At periodic equality no gap can be clipped strictly, and every window must have equality in (2). Thus every four consecutive gaps consist of three zeros and a single $1/\sqrt2$ before normalization. This proves the grid assertion.

## 3. Attainment

Divide the twelve coordinates into three blocks of four. Let $A$ consist of zero and the three shifts equal to $1/2$ throughout exactly two blocks and zero elsewhere. Let $v$ have two coordinates equal to $1/2$ in each block and zero elsewhere. At height $k/\sqrt2$ take all four cosets with shifts $kv+A$ of the standard $D_{12}$. At a common height two different cosets differ in eight half-integer coordinates, giving squared distance at least two. At adjacent heights all differences have six half-integer coordinates, giving squared distance at least $6/4+1/2=2$ including the height. Larger gaps suffice by themselves. This attains the upper bound.
