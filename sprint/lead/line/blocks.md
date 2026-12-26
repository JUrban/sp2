# Sharp density with independent rotations on lines, planes and three-spaces

**Theorem.** In $\mathbb R\times\mathbb R^{13}$ pack complete disjoint layers
$$
 \{h_i\}\times(x_i+U_iD_{13})
$$
at minimum separation $\sqrt2$, with arbitrary heights (possibly repeated) and shifts. Assume a common orthogonal decomposition of the internal space into subspaces of dimensions at most three such that each frame $U_i$ consists of bases of these subspaces. The bases may vary independently with layer and subspace. Every interval of length strictly less than $1/2$ contains at most four occurrences. The sharp upper number density is **four**, equivalent to center density $1/32$.

Even the orthogonal decomposition need only exist locally for each five occurrences of span less than $1/2$. This improves the [planar theorem](README.md). Arbitrary internal orientations remain open.

## A budget on a single pair

Suppose five such layers exist in the short interval. Double the heights and stretch slightly, keeping span less than one. For each pair let $v$ be the resulting height gap and $D$ the infimal squared internal distance. Then
$$
 7<4D,\qquad 8\le4D+v^2,
$$
the second inequality strict when heights differ. Use doubled internal coordinates throughout the proof. Axes are unoriented lines. Two frames on a block are equal when their axes agree up to permutation.

A pair must have a shared axis. Otherwise average the second layer in the coordinates of the first over the closure of its translations modulo the doubled integer grid. The [pair averaging argument](../../../geometry/line13/README.md#1-five-sets-of-coordinate-axes) gives $4D\le13/2$ in these units. Its hypothesis $D\ge6/5$ holds here, and a coordinate has trivial translation subgroup only on a shared axis. Indeed a unit vector in $D_{13}^*=\mathbb Z^{13}\cup(\mathbb Z+\tfrac12)^{13}$ is a coordinate vector.

For this pair remove all shared axes from consideration temporarily. Each residual block is one of the following.

* A plane with different frames has cost at most $2/5$ by the [square-grid estimate](README.md).
* An ordinary three-space has cost at most $5/6$ by the [three-space estimate](three.md).
* An exceptional three-space, corresponding to $Q_*$, has cost at most $11/9$.

Here cost means squared residual for the sum of doubled **integer** grids, before parity correction. Denote the respective numbers of blocks by $p,b,k$, and put $c=2p/5+5b/6+11k/9$. Write $t$ for the circle distance of the doubled offsets on each shared axis, $Q=\sum t^2$, and $m$ for the largest absolute coordinate residual over all thirteen axes, in coordinates of the first frame after the grid choices. Use nearest representatives, taking limits if necessary. Thus $m\le1$. For any given choices one can correct parity by flipping a largest coordinate, at extra cost $4(1-m)$. The two integer translation sums can then both be made even by translating both along a shared axis.

We have $13m^2+4(1-m)>7$, hence $m>13/20$. On an exceptional block the squared residual actually satisfies
$$
 |x|^2\le\frac{11}9-\frac35(1-m).
$$
Indeed in the normal coordinates of $Q_*$, the residual from the nearest point of $2\mathbb Z^3+\tfrac23\mathbb Z\mathbf1$ has mean $\mu$ with $|\mu|\le1/3$ and components $x_i=\mu+z_i$ with $|z_i|\le2/3$. These inequalities follow by comparing the nearest point with its translates by $\pm(2,2,2)/3$ and $\pm(4,-2,-2)/3$ and permutations. Change all signs if necessary so $\mu\ge0$. Put $r=\max z_i$. If $r\le1/3$ then $\sum z_i^2\le2/3$ by the zero sum, giving $|x|^2\le1$. Otherwise the sum of squares is at most $r^2+4/9+(2/3-r)^2$ by convexity with one component fixed at $r$. Therefore
$$
 \frac{11}9-|x|^2\ge(1/3-\mu)(1+3\mu)+2r(2/3-r)
 \ge\tfrac23(1-\mu-r)\ge\tfrac23(1-m).
$$

Consequently
$$
 7<4D\le c+Q+(4-3k/5)(1-m).
$$
Four differing three-spaces are impossible. In that case $Q\le m^2$, and the right side is at most $44/9+m^2+(8/5)(1-m)$, since $7/18>(3/5)(1-m)$. This is less than seven on $[13/20,1]$ by convexity. Otherwise
$$
 c-\tfrac35km\le \tfrac56(b+k)+\tfrac25p\le 3,
$$
using $7/18<39/100$, $b+k\le3$ and $3(b+k)+2p\le12$. It follows that $Q>(4-3k/5)m$ and
$$
 4D\le c+\sum t .
$$
In fact $\sum t\ge Q/m$. This linear bound is valid even when $c\ge3$, which is useful when several blocks vary at once.

## Reduction to one block or two exceptional blocks

If four layers have the same frame on one block, give the fifth layer this frame there too, leaving its shift unchanged. This preserves separation. Indeed the new difference set for each affected pair is contained in the old one. Transfer the fifth layer's integer translation on that block to the other layer with opposite sign, leaving zero in the fifth layer's block. Both parities change by the same amount, so correct both together on any originally shared axis. This proves the containment and allows the operation to be repeated.

Split off any axes common to all five frames of a block. For a varying block of dimension $d$ subtract its total cost from $6d$ to define its loss. Each axis shared among $s$ layers costs at most $\lfloor s^2/4\rfloor$ among them by the semicircle cut applied to $t$. Across different frames use the fixed costs of the preceding section in addition to any shared axes. The height costs at most six, by applying the same cut to the stretched heights and using $v^2\le v$. The total loss must be **strictly below four** since $14\cdot6-10\cdot8=4$ and either some separation was stretched or the height column has zero cost.

* A varying plane loses at least $18/5$ by the [plane table](README.md#aggregate-budget) after removing $4+1$.
* A three-space with a $3+2$ split and no axis common to all five loses at least $18-9-6\cdot 11/9=5/3$. For an ordinary pair of frames it loses at least four.
* With three distinct frames in a three-space, loss is at least three, by the [three-class table](../../a53/three/README.md). With four or five distinct frames it is at least four by the [four- and five-class estimates](../../a01/three/README.md). These block estimates use only the shared-axis cut and the costs above.

If no block varies, the [common-frame theorem](../../a17/line14.md) rules out the five occurrences. A single varying plane is excluded by the [planar theorem](README.md). For one varying three-space, first apply the [three-class proof](../../a53/three/README.md) if needed. For the exceptional $3+2$ split the [eleven-column estimate](../../a17/three/README.md) gives three within-class costs exceeding $10/9$ individually. Their sum plus the mixed costs to a fourth point exceeds nine. This contradicts the [three-point inequality](triple.md), also [proved by hand](../../a01/three/analytic.md). An alternate rounding argument is [available here](../../a53/three/pair.md).

This leaves just two three-spaces with exceptional $3+2$ splits. Their partitions can differ. The following [double-block argument](double.md) excludes this case. As in the planar theorem, counting the layers using the four-step spacing and the uniform tile diameter gives number density at most four, attained by the [parallel example](../../../geometry/unions.md). $\square$
