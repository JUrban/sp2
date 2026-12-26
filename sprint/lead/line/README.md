# Sharp density for checkerboard layers with independent planar rotations in 14D

**Theorem.** Normalize the minimum center separation to $\sqrt2$. Take disjoint full layers
$$
 \{h_i\}\times(x_i+U_iD_{13})\quad\text{in}\quad
 \mathbb R\times\mathbb R^{13}.
$$
Allow arbitrary heights, including repetitions, and arbitrary shifts. Suppose the internal frames consist of orthonormal bases on a common orthogonal decomposition into lines and planes. Within each plane each layer may rotate independently. The sharp upper number density is **four**, or center density $1/32$. In fact any interval of length strictly less than $1/2$ contains at most four layers.

It suffices that every five occurrences of span below $1/2$ admit such a decomposition, possibly a different one for each five. In particular there can be as many as six independent planar rotations per layer. For just one varying plane the difficult case is a split of three layers against two. Each family of columns in a single frame has a nearly exhausted distance budget in this case, forcing a contradiction by rounding only the common columns.

## Projected gaps and rotation cost

Suppose five layers occur in such an interval. Put $v_e=2|h_i-h_j|<1$ on each of the ten pairs $e=ij$, and let $D_e$ be the infimum of squared distances between internal points of the two layers. Then
$$
 4D_e+v_e^2\ge8,\qquad 4D_e>7 .
$$
We regard two frames in one plane as identical when they agree up to signs and permutation, so their two axes coincide. Distinct frames in that plane have no axis in common.

For distinct frames in a plane the sum of their integer grids has squared covering radius at most $1/10$, using infimal distances. To recall the [planar rotation argument](../../a46/rotation.md), the sum is invariant under a quarter turn. If nondiscrete, a sequence of nonzero vectors tending to zero and their quarter turns gives arbitrarily fine square subgrids. Otherwise a shortest nonzero vector and its quarter turn generate the sum by nearest-integer rounding in that basis. The index over either original grid is at least five. Indeed denominators from one to four permit only coordinate unit vectors by the two-square test, and the index would clear all denominators. Thus the new square has area at most $1/5$, proving the radius bound.

Let $k_e$ be the number of differing planes on a pair. Write $c_e=2k_e/5$ for their total cost in units of four times squared distance. In every remaining shared axis let $t\in[0,1]$ be the circle distance of the two doubled shifts modulo two in a common choice of sign. Write $Q=\sum t^2$ over these axes and $m=\max t$. There is at least one such axis since 13 is odd. Then
$$
 4D_e\le c_e+Q+4(1-m).
$$
Indeed first choose integer translations on the differing planes with costs arbitrarily close to their infima. On shared axes the difference of the two remaining integer translation vectors must have a prescribed parity of its coordinate sum, and that is sufficient since both individual parities can then be realized. Use nearest integers with at most one flip at a largest residual.

Consequently $Q>3-c_e+4m$ with $c_e\le12/5$. For any $c_e\le c<3$ put
$$
 w_c(t)=\frac{(7-c)t^2}{3-c+4t}.
$$
We have $t^2\le w_c(t)\le t$, and
$$
 \sum(w_c(t)-t^2)\ge\frac{4(1-m)Q}{3-c+4m}\ge4(1-m).
$$
Thus the required eight units are paid by $c_e$, the sum of $w_c$ on shared axes and the height cost $w_c(v_e)$. Here the number $c$ may be a common upper bound for all the $c_e$.

## Aggregate budget

Each column present in all five layers, including height, costs at most six in total, since $w_c(t)\le t$ and a random semicircle cut separates any pair with probability $t$. More generally a shared axis for a group of $r$ layers costs at most $\lfloor r^2/4\rfloor$ among them. For one plane split its five frames into groups of equal axes. Within each group use both axis estimates, and across groups charge $2/5$ for each pair as above.

| Group sizes | Upper cost for the plane | Loss from 12 |
|---|---:|---:|
| 5 | 12 | 0 |
| 4, 1 | 9.6 | 2.4 |
| 3, 2 | 8.4 | 3.6 |
| 3, 1, 1 | 6.8 | 5.2 |
| 2, 2, 1 | 7.2 | 4.8 |
| 2, 1, 1, 1 | 5.6 | 6.4 |
| 1, 1, 1, 1, 1 | 4 | 8 |

The available budget is $14\cdot6=84$ and the demand is $10\cdot8=80$. Thus at most one plane varies, with groups $4,1$ or $3,2$. When no plane varies or the split is $4,1$ there are four occurrences with a common translation lattice. By [the parallel-layer theorem](../../a17/line14.md) these already exclude even a single center in the fifth layer. Indeed it could be repeated by their common translation lattice without violating any of the separations.

## The remaining split

Now $c=2/5$ suffices. Abbreviate $w=w_c$. On each of the twelve common columns, eleven axes and height, put $L=6-\sum_e w(t_e)$. Then $\sum L\le 84-80-3.6=2/5$. For any distinguished pair of distance $t$ in a column,
$$
 L\ge\psi(t)=2(1-w(t)-w(1-t)).
$$
The proof is the [two-class circle loss argument](../../a17/cover13.md#circle-costs-and-their-loss). In detail, fix the two phases at $0,t$ modulo two. Maximizing the sum of $w$ over the others reduces to vertices of the domains cut out by integral phase differences in $[0,2]^3$, by convexity of $w$ on each affine distance piece. At a vertex each phase is congruent to $0$ or $t$ modulo one, since a class of phases not so pinned could move together. For $0<t<1$ there are thus two antipodal pairs of positions. The cost is affine in $w(t),w(1-t)$, whose sum is at most one. At $(0,0)$ the two within-group cuts give at most four, while at $(1,0)$ and $(0,1)$ a cut of five points gives at most six. Interpolating proves the bound, immediate also at the endpoints.

By concavity and symmetry of $\psi$ we have $\psi(t)\ge\psi(1/4)>2/5$ for $1/4\le t\le3/4$. Thus every comparison is near ($t<1/4$) or far ($t>3/4$). Near is transitive by the triangle inequality and this dichotomy. Three mutually far phases cannot occur because their three circle distances sum to at most two. Therefore the far pairs in any column form a cut, at most six.

Let $N_e$ count the common columns where $e$ is far. For $0\le t\le1/4$ convexity gives $w(t)\le 4t w(1/4)$ and concavity gives $\psi(t)\ge4t\psi(1/4)$. As $w(1/4)<\psi(1/4)/3$, each pair has common cost at most $N_e+2/15$. Each of the six cross pairs has only $2/5$ additional budget and needs eight, so $N_e\ge8$. The four pairs within groups have at most six additional units **in total** from the two varying axes. Hence their $N_e$ sum to at least $32-6-4(2/15)>25$. This contradicts
$$
 \sum_e N_e\le12\cdot6=72.
$$

This proves the local claim. In an interval of length $L$ there are at most $8L+O(1)$ occurrences by the four-step spacing. The fundamental tiles of the internal lattices have volume two and uniformly bounded diameter, giving upper number density four by the [cube count](../../a01/README.md). The [fixed-frame construction](../../../geometry/unions.md) gives equality. $\square$
