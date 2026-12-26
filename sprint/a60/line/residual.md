# A 14D criterion without a common decomposition

Consider full layers of $D_{13}$ in arbitrary internal orientations at separation $\sqrt2$. For a pair of layers remove every common coordinate line of the two frames. The remaining spaces coincide and have some dimension $r$. In that space let $L,L'$ be the two full **integer** grids and $x$ the projection of the difference of the shifts. Use undoubled internal coordinates here.

**Theorem.** A sufficient hypothesis for the sharp upper number density four is the following local test for each five occurrences of span strictly below $1/2$. Either they admit [the decomposition into blocks of size at most three](../../lead/line/blocks.md), or for each of the ten pairs
$$
 \operatorname{dist}(x,L+L')^2\le r/12. \tag{1}
$$
In particular it suffices that each pair's residual intersection $L\cap L'$ have rank at most two, irrespective of how many axes differ or how the differing subspaces vary with the pair. The condition on rank allows arbitrary shifts. Condition (1) is intrinsic, since changing a layer representative by a checkerboard translation changes $x$ by a member of $L+L'$.

This gives a different regime from the theorem with independent small rotation blocks. For instance residual intersections can vanish for every pair of five generic frames on the same nine-space, with four common axes outside that space. The statement also allows large residual blocks when the actual shifts satisfy the indicated distance test. It leaves unrestricted relative frames and shifts open.

## Pair charge

Suppose five such layers occur within the given span and use (1). Adopt the scaling of [the block argument](../../lead/line/blocks.md), stretching doubled heights by a common factor slightly above one with span still less than one. For each pair let $D$ be its infimal squared internal distance in the original coordinates and $v$ its stretched height gap. Thus $4D>7$ and $4D+v^2\ge8$, the latter strict when the heights differ. The same averaging argument ensures at least one shared axis.

On all shared internal axes use doubled circular distances $t$ of period two. Put $Q=\sum t^2$, $c=4\operatorname{dist}(x,L+L')^2$. The parity correction at the maximum component $m$ in the first frame, including the differing subspace, gives
$$
 7<4D\le c+Q+4(1-m),\qquad 13/20<m\le1.
$$
This works exactly as in the block proof. Use a limiting residual if the sum of grids is nondiscrete. For $r\ge10$ the upper bound is at most $r/3+(13-r)m^2+4(1-m)$, below seven by convexity on $[13/20,1]$ for each such $r\le13$. Thus $r\le9$ and $c\le3$. We get $Q>4m$, so $\sum t\ge Q/m$ pays the parity correction. In conclusion
$$
 4D\le \sum t+r/3. \tag{2}
$$
At $r=2$ we may improve the last term to $2/5$ by the [planar grid bound](../../lead/line/README.md#projected-gaps-and-rotation-cost).

## Counting multiplicities

Split off every line common to all five frames. Let $k$ denote the remaining dimension. If $k\le3$, use the small-block theorem. Otherwise let $n_j$ count the lines appearing in exactly $j$ of the five residual frames of dimension $k$, and put $h=n_4$. There are no lines of multiplicity five. The $h$ lines of multiplicity four are mutually orthogonal since any two occur together. In particular $h\le k$.

We have $n_1\ge h$. To see this, for each index $i$ let $H_i$ be the span of the lines of multiplicity four absent from frame $i$, and put $h_i=\dim H_i$. Any line of frame $i$ of multiplicity at least two is perpendicular to $H_i$, since it occurs also in another frame which contains every line spanning $H_i$. Hence at least $h_i$ lines of frame $i$ are singletons. Write their number as $h_i+\ell_i$, so $\ell=\sum_i\ell_i=n_1-h\ge0$. If $\ell_i=0$, those singleton lines are a basis of $H_i$. In particular $h_i=1$ implies $\ell_i\ge1$, as otherwise that one line would not be absent.

On a line of multiplicity $j$ the total cost in (2) is at most $g(j)=\lfloor j^2/4\rfloor$ by a random semicircle cut. The sum of the ten $r$'s equals $10k-\sum_j\binom j2 n_j$. Thus the total charge in the varying space is at most
$$
 \frac{10k}3+\sum_{j=1}^4\left(g(j)-\tfrac13\binom j2\right)n_j
 =\frac{10k}3+\tfrac23 n_2+n_3+2h
 =5k+\frac{h-\ell}{3}. \tag{3}
$$
The last identity uses $\sum j n_j=5k$. The $13-k$ common internal columns and the stretched heights cost at most $6(14-k)$. Consequently the varying space must contribute **strictly above** $6k-4$, by stretching or by the zero cost of constant heights. Thus
$$
 h-\ell>3k-12. \tag{4}
$$
This excludes $k\ge6$ immediately.

## The remaining dimensions

If $h=k$, the lines of multiplicity four span the whole varying space. The other lines of each frame are a basis of $H_i$, since it already contains the other $k-h_i$ multiplicity-four lines. The spaces $H_i$ are mutually orthogonal, each with four identical frames and one possible outlier. Apply the $4+1$ replacement of [the block proof](../../lead/line/blocks.md#reduction-to-one-block-or-two-exceptional-blocks) on each $H_i$. Its argument uses no dimension assumption. It needs a shared line on each original pair at each step, ensured by averaging since each replacement preserves separation. The resulting common-frame packing contradicts [the aligned theorem](../../a17/line14.md).

Also $h=k-1$ and $\ell=0$ are impossible. In each frame the singleton lines are exactly a basis of the missing span $H_i$, leaving the same one-dimensional orthogonal complement in every frame. This would give another common line. These two observations settle $k=5$ by (4).

For $k=4$ we are left with $h\le3$ and $h>\ell$. At least one $h_i\ge2$, since every $h_i=1$ forces $\ell_i\ge1$. Thus four of the frames agree on at least two of the four dimensions, with at most a plane remaining. If these four agree throughout they already rule out the fifth by [the aligned theorem](../../a17/line14.md). Otherwise at least three pairs among the four differ, each on exactly a plane. The improvement in (2) saves $3(2/3-2/5)=4/5$ in (3). But $h-\ell\le2$, since the case $(h,\ell)=(3,0)$ was already excluded. Hence the saving is larger than the excess over $6k-4$, a contradiction.

This proves the five-layer exclusion. Four-step spacing, the common tile volume two and the [attaining example](../../../geometry/unions.md#layer-extension-with-a-common-grid-in-dimensions-1416) finish the density theorem.

## Rank criterion

For a pair the closure of $L+L'$ has dual $L\cap L'$ by self-duality of integer grids. As in [the three-space argument](../../lead/line/three.md#reducing-to-a-short-list), on the orthogonal complement of the continuous subspace the sum closure is a full lattice. A shortest dual vector has squared length $a\ge2$, since a unit vector would be a common axis. In rank two the shortest projected second vector has squared length $b\ge3a/4$ by lifting and reducing along the first. Integral pairing with the lifted basis can therefore be achieved at squared cost at most $(1/a+1/b)/4\le7/24$ by successive orthogonal moves. The rank-zero and rank-one cases omit terms and are even easier. When $r\ge4$ this is below $r/12$, as needed. For $r=3$ rank two is impossible since two independent common integer vectors also give a third by the cross product, up to orientation. For $r=2$ the planar bound is stronger than (1), and $r=1$ cannot occur. This proves the claimed sufficient rank condition.
