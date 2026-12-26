# A larger alignment threshold for two full D7 layers

If the squared projected gap of two layers is strictly less than $5/8$, their translation lattices are identical. We allow arbitrary shifts and independent rotations and use the minimum separation $\sqrt2$.

Indeed every point of the second layer has squared internal distance $D>11/8$ from the first. In the first frame let $a_i$ be the coordinate rounding errors in absolute value. By [the weighted rounding estimate](../../../geometry/weak-triples.md),
$$
 D\le\sum_i\min(a_i/2,9a_i^2/4).
$$
For each axis that varies modulo one on the second layer the corresponding term has mean at most $1/8$ on the closure by the circle estimate there. Every fixed axis contributes at most $1/4$. Thus at most two axes can vary. Fixed axes are shared by the [dual axis test](../../../geometry/rotated-d8.md), so exactly one varying axis is impossible. When all are fixed the frames agree up to a signed permutation.

For two varying axes use the [planar rotation argument](../../a46/rotation.md#no-residual-dimension-and-all-three-groups-nonempty). The five shared axes can be matched and the remaining relative transformation is a planar orthogonal matrix $O$. On the remaining plane the translation difference group is $\mathbb Z^2+O\mathbb Z^2$ since both parities can be corrected on shared axes. This group is invariant under a quarter turn. If nondiscrete it contains arbitrarily fine square lattices. Otherwise a shortest nonzero vector and its quarter turn generate the group, since rounding in their basis gives a remainder of strictly smaller length. Its index over $\mathbb Z^2$ is at least five. Indeed if the index were $m\le4$, the columns of $mO$ would be integer vectors of length $m$, necessarily axis vectors. This contradicts variation on those axes.

Consequently any translation on that plane can be reached with squared error at most $1/10$, using the covering radius of the square lattice of covolume at most $1/5$. The remaining five coordinates cost at most $5b^2+1-2b\le5/4$ by rounding and correcting parity on a coordinate of maximum absolute error $b\le1/2$. This gives internal separation squared at most $1/10+5/4<11/8$, impossible.
