# A pairwise condition for rotations in fourteen dimensions

**Theorem.** In $\mathbb R\times\mathbb R^{13}$ take complete disjoint layers
$$
 \{h_i\}\times(x_i+U_iD_{13}),\qquad
 D_{13}=\{z\in\mathbb Z^{13}:\textstyle\sum z_j\in2\mathbb Z\}
$$
at separation at least $\sqrt2$. Allow arbitrary translations and heights with repetitions. For a pair of frames delete the coordinate lines shared by both. In their orthogonal complement form the two ordinary integer grids spanned by the remaining axes. Assume the intersection of these grids has rank at most one for each pair of height difference below $1/2$.

Then every interval of length below $1/2$ contains at most four occurrences. The sharp upper number density is **four**, equivalent to center density **$1/32$**. The hypothesis permits changes of frame in spaces of arbitrary dimension up to thirteen. It concerns the grids of the frames through zero and imposes no arithmetic condition on the offsets.

More generally, on each five occurrences of span below $1/2$ one may use any of the following tests, separately for each set of five.

1. The frames admit the [common decomposition through dimension four](../../a17/rotation/blocks.md).
2. The rank condition above holds on the ten pairs.
3. At most one axis is common to all five, and the rank on each pair after deletion is at most two.

## A pair estimate

Suppose there are five such occurrences. For pair $i,j$ write $D$ for the infimal squared internal distance, $r$ for the number of axes left in each frame after the pairwise deletion, and $k$ for the intersection rank. Write $t$ on each shared line for the circular distance modulo two of twice the offsets, thus $0\le t\le1$. We claim
$$
 4D\le \sum_{\text{shared lines}}t+k. \tag{1}
$$

To see this, fix any site of the second layer. In the first frame take the distances $a_\ell\in[0,1/2]$ of its offset from the first layer origin to the nearest integers, and put $M=\max a_\ell$. Rounding and possibly changing the coordinate at $M$ to restore parity gives
$$
 7/4<D\le\sum_\ell a_\ell^2+1-2M .
$$
Thus $M>0$ and $\sum a_\ell^2>2M$. Since
$$
 \sum a_\ell(1/2-a_\ell)\ge\frac{1-2M}{2M}\sum a_\ell^2\ge 1-2M,
$$
we obtain $4D\le 2\sum a_\ell$. Each shared line contributes exactly $t$.

On the remaining coordinates let $Q$ be the orthogonal matrix of the second frame relative to the first. The group
$$
 L=\{u\in\mathbb Z^r:Q^\top u\in\mathbb Z^r\}
$$
is the intersection in the first frame. Select $k$ coordinates on which projection is injective on the real span of $L$, by a nonzero minor. On the other $r-k$ coordinates the projections of $2Q\mathbb Z^r$ are dense modulo one. Indeed if a nonzero integer character on them vanished modulo one on every such translation, its frequency vector $f$, extended by zeros, would have $2f\in L$, contradicting injectivity.

For completeness, the density assertion follows by averaging these translations over integer boxes. Each nonconstant character has mean tending to zero by the geometric series in at least one variable. By uniform approximation of continuous functions on a torus by trigonometric polynomials, these averages converge to the uniform integral. A continuous nonnegative function supported inside any given open box and positive somewhere then proves that the box is visited.

These even translations in the second layer respect both its parity and all shared coordinates. We can make the $r-k$ distances simultaneously arbitrarily small. The remaining $k$ coordinates cost at most one each in $2\sum a_\ell$, proving (1).

## Counting across the five frames

Delete axes common to all five and let the remaining space have dimension $d$. For $d\le4$ the independent-block theorem applies. Suppose $d\ge5$. In the remaining space let $h,j,q$ count lines occurring in four, three and two frames, respectively. All lines counted by $h$ or $j$ are pairwise orthogonal, since any two occur together in some frame. Every line counted by $q$ is perpendicular to every one counted by $h$. Thus
$$
 h+j\le d,\qquad 3j+2q\le5(d-h).
$$
The second inequality counts incidences in the orthogonal complement of the $h$ lines, with at most $d-h$ incidences per frame there.

Over a line present in $s$ layers the total of the $t$ values is at most $\lfloor s^2/4\rfloor$. A uniformly rotated semicircle separates a pair with probability $t$, and any cut separates at most that many pairs in total. The ten squared differences of doubled heights sum to **less** than six. Indeed the range is below one, the same cut estimate applies to the absolute differences, and squaring strictly decreases any positive difference. When all heights agree the sum is zero.

Write $K=\sum_{i<j}k_{ij}$. By separation and (1) we must have
$$
 80<6+6(13-d)+4h+2j+q+K .
$$
Thus it suffices to show $4h+2j+q+K\le6d-4$.

Under test 2, $k_{ij}\le r_{ij}/3$. This is immediate for $r_{ij}\ge3$. A single residual axis would be shared. In two dimensions the intersection of two square grids is closed under quarter turns, so one nonzero vector would force rank two. Summing the numbers of pairwise unshared axes gives
$$
 3K\le10d-6h-3j-q .
$$
Therefore
$$
 4h+2j+q+K\le 10d/3+2h+j+2q/3
 \le 5d+h/3\le16d/3 .
$$
For $d\ge6$ this is at most $6d-4$. At $d=5$ the left side is an integer at most $26$, still sufficient.

Under test 3, $d\ge12$ and $K\le20$. Now $4h+2j+q\le4h+5(d-h)/2+j/2\le4d$, and $4d+20\le6d-4$. This proves the claimed exclusion in all cases. In fact (1) permits the aggregate test $4h+2j+q+K\le6d-4$ directly with no individual rank bound.

As in the [block theorem](../../a17/rotation/blocks.md#4-density), at most four occurrences per half-open interval of length $1/2$ and covolume two give upper number density four. The [common-frame example](../../../geometry/unions.md#layer-extension-with-a-common-grid-in-dimensions-1416) has $r=k=0$ on every pair and attains this bound. $\square$

## Scope and consequences

For a fixed pair with prescribed shared axes and at least two other coordinates, almost every relative orientation in the remaining space has $k=0$. Each nonzero common vector would require sending one specified integer vector to another, a countable union of sets of Haar measure zero. A rank of one allows an additional integer coincidence. For example fix the all-ones vector in a five-space and take a generic rotation of its perpendicular four-space. Only integer multiples of the fixed vector belong to the intersection, by the same countable argument. Generically every matrix entry is nonzero, excluding a common coordinate decomposition of that five-space into smaller blocks.

The new theorem can also replace the 14D input in the [slicing argument](../../a17/rotation/fifteen/slices.md). Under its conditions on shared offsets, the remaining thirteen-dimensional frames may satisfy any of the three tests here on each five slices used. Slicing changes only the shifts and the prescribed parity in the remaining dimensions. These are allowed in the theorem. Thus the same sharp number densities eight and sixteen follow for these further 15D and 16D families, including the perturbed slices with the stated length condition.

