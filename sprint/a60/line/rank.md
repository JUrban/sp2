# Only test the intersection rank where at least four axes differ

Here is a stronger version of the [residual-rank consequence](residual.md#rank-criterion). For each pair let $r$ be the dimension left after removing all common coordinate lines, and $L,L'$ the two remaining integer grids. As before all shifts are unrestricted.

**Theorem.** In the 14D layer problem, it suffices to hypothesize
$$
 \operatorname{rank}(L\cap L')\le2\qquad\text{on pairs with }r\ge4. \tag{1}
$$
This test is needed only within each five occurrences of span below $1/2$ for which the block theorem does not already apply. Then the sharp upper number density is four. In particular any number of arbitrary changes on three or fewer axes can coexist with changes in higher-dimensional subspaces whose grid intersections have low rank. No common decomposition is assumed for (1).

## Pair savings

Call frames rationally related if the relative orthogonal matrix has rational entries. This is an equivalence relation. On a rational pair the residual intersection has rank $r$, since a common denominator clears every entry, so (1) requires $r\le3$. On a nonrational pair the following upper bounds hold for $c=4\operatorname{dist}(x,L+L')^2$ in the notation of [the residual estimate](residual.md).

* For $r=2$, $c=0$. One common nonzero integer vector would supply an independent common vector by a quarter turn.
* For $r=3$, $c\le1/2$. Two independent common integer vectors would supply a third by cross product. Thus the rank is at most one, giving the bound by adjustment along the shortest dual vector.
* For $r\ge4$, $c\le1$. Use [orthogonal moves](residual.md#rank-criterion) in the dual of the sum closure. For a rank-two dual, $a\ge2$ and $b\ge3a/4$ give $1/a+1/b\le1$ except possibly for $a=2,b<2$. The second basis vector after lifting has integral squared norm and inner product zero or one with the first, up to sign. Thus $b=3/2$ in the remaining case, and the basis Gram matrix has diagonal two and off-diagonal one. Its dual basis has squared lengths $2/3$ and angle $120^\circ$. A parallelogram of that basis splits into two equilateral triangles of circumradius squared $2/9$. Each point in a triangle lies within the circumradius of a vertex, since the barycentrically weighted average of squared vertex distances equals the squared circumradius minus squared distance from the circumcenter. Hence $c\le8/9$ in this case as well.

Thus every nonrational pair saves **at least $1/3$** from the nominal charge $r/3$. Among rational pairs the only possible overcharge is on exceptional three-axis changes, by [the three-space bound](../../lead/line/three.md) and the planar bound. Each such pair costs at most $11/9$, an excess of $2/9$. All these charges are at most three, so the shared-axis linear estimate of [residual.md](residual.md#pair-charge) applies directly.

## Exceptional changes and rational classes

For an exceptional pair, write $W$ for its varying three-space. A third frame rationally related to them both must share **all** their common axes. Indeed it can contain axes in $W$ from at most one member of the pair, as their relative matrix in $W$ has no zero entries and no shared axes. If even one outside axis were missing, the residual dimension against the other member would be at least four, impossible. Thus every rational class containing an exceptional pair varies only within that pair's $W$.

In such a class the graph of exceptional pairs is triangle-free, including when some frames coincide. Given two exceptional changes from a common frame, either the outer frames agree, or they differ by a matrix of denominator nine. This follows by the [three-class argument](../../a53/three/README.md#triangles-of-frames), or by writing the two changes up to right signed permutations as $I-2vv^\top/3$ and $I-2ww^\top/3$ for sign vectors $v,w$. Distinct sign lines have $v^\top w=\pm1$, so every entry of nine times the relative product is nonzero modulo three. In particular a class of size $n$ has at most $\lfloor n^2/4\rfloor$ exceptional pairs. For example sum the two endpoint degrees on each edge. They total at most $n$ on each edge by triangle-freeness, and the sum of their squares over vertices is at least the squared degree sum divided by $n$.

If there is just one rational class, any exceptional pair gives the original three-space theorem, and otherwise all pairs meet [the residual criterion](residual.md). Suppose there is more than one class. There are at least four nonrational pairs and at most four exceptional pairs, by the class-size partitions of five. We therefore save **at least $4/9$ in total** from the varying-space bound (3) of [residual.md](residual.md#counting-multiplicities).

## Finishing the count

Use $k,h,h_i,\ell,\ell_i,H_i$ from that proof. At $k\le3$ the block theorem applies directly. At $h=k$ use the same $4+1$ alignment on all the spaces $H_i$. Otherwise
$$
 6k-4<5k+(h-\ell)/3-4/9
$$
is necessary for the five occurrences, so $h-\ell>3k-12+4/3$. Since $h\le k-1$, only $k=4$ and $h-\ell\ge2$ survive.

If $\ell=0$, split off all the $H_i$, each common as a subspace of the five frames since the missing lines are replaced there by a singleton basis. These pieces have dimension at most three and the remaining space has dimension at most two, giving the block theorem. Otherwise $h=3,\ell=1$. Let $i$ be the unique index with $\ell_i=1$. Split off every $H_j$ for $j\ne i$. If any is positive-dimensional the remaining dimension is at most three and the block theorem applies again. If none is, then $h_i=3$, so the other four frames coincide on three of their four varying axes. They therefore coincide throughout, excluding the fifth by [the common-frame theorem](../../a17/line14.md). This proves the claimed bound.

## Heights

The [endpoint and finite stability statements](height.md) also extend to (1), with the same caveat on spans at or beyond $1/2$. In fact they extend to the full [residual criterion](residual.md). To see this, in the notation of (H) we still have $m>13/20$ and exclude $r\ge10$ under the residual criterion using the strict upper gaps of [the pair calculation](residual.md#pair-charge). In both proofs use $Q\ge3-c+4m-\eta$ with $c\le3$. Using $\sum t-Q\ge(1-m)Q/m$ therefore loses at most $\eta$ in the linear estimate. The aggregate demand is at least $80-20\eta$ after normalizing the height span and allowing this loss on every pair. The fixed upper bounds in the two proofs have denominator dividing 45. Thus whenever a listed aggregate upper bound is at most 80, it either excludes the configuration or forces the height loss $6-\sum v^2\le20\eta$. The latter gives $d\le20\eta$ directly as in [the height argument](height.md#uniform-costs-close-to-the-endpoint). All other cases reduce to the small-block or aligned theorem without changing heights. In the case of four aligned frames and one other, repeat any one center of the latter by the common translation lattice, preserving all required separations. This justifies applying (H) as well.
