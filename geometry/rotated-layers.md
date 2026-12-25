# A three-layer inequality for independently rotated checkerboard lattices

Take Euclidean separation $\sqrt2$, and write $D_j$ for the integer lattice with even coordinate sum. A layer over a base point $p$ consists of $\{p\}\times(t+UD_j)$ with $U$ orthogonal. All layers are disjoint, and offsets and orientations may vary arbitrarily. Different layers may lie over the same base point.

**Theorem.** For a line as base, the following are sharp upper number densities. The last three rows come from one estimate for triples, which also applies over higher-dimensional bases.

| Total dimension | Layers | Maximum occurrences in any interval shorter than $L$ | $L$ | Sharp number density |
|---:|---|---:|---:|---:|
| 9 | $D_8$ | 2 | $1$ | $1$ |
| 10 | $D_9$ | 2 | $\sqrt3/2$ | $2/\sqrt3$ |
| 11 | $D_{10}$ | 2 | $1/\sqrt2$ | $\sqrt2$ |
| 12 | $D_{11}$ | 2 | $1/2$ | $2$ |

See [the 9D argument](rotated-d8.md), [a separate 10D proof](rotated-d9.md), and [fixed orientations, attaining lattices and the 9D comparison with Salmon](../local/d8-line-fibers.md). These are upper bounds for the indicated families. The 9D family contains a packing of the best known unrestricted density.

## A pointwise rounding inequality

Let $a_i\in[0,1/2]$ be the coordinatewise distances of a vector $x$ to the nearest integer, $m=\max a_i$, $D=\operatorname{dist}(x,D_j)^2$. Define
$$
 w(a)=\frac{5a^2}{1+8a}.
$$
If $D\ge5/4$, then
$$
 D\le\sum_i w(a_i).
$$
Indeed, the worst parity correction gives $D\le1-2m+\sum_i a_i^2$, hence $\sum_i a_i^2\ge1/4+2m$. Now
$$
 \sum_i (w(a_i)-a_i^2)
 =\sum_i a_i^2\frac{1-2a_i}{1/4+2a_i}
 \ge(1-2m)\frac{\sum_i a_i^2}{1/4+2m}\ge1-2m .
$$
Also $0\le w(a)\le a/2$, with equality in the latter only at 0 and $1/2$.

## Averaging a coordinate

Take a uniform point on a translate of a nontrivial closed subgroup of the circle $\mathbb R/\mathbb Z$. If $A$ is its distance to zero, then
$$
 \mathbb E w(A)\le 1/8.
$$
For the whole circle or even finite order this follows from $w(A)\le A/2$, since the mean of $A$ is $1/4$ by pairing antipodes. For order $k$ odd, the mean is maximized at a translate containing $1/2$. Indeed $w$ is convex and increasing, with $w''(a)=10/(1+8a)^3$. On $[-1/2,1/2]$ the sum of $w(|x|)$ over $k$ equally spaced representatives is convex in the starting point. The endpoint positions have equal sums. For $k=3$ the maximum is
$$
 (w(1/2)+2w(1/6))/3=31/252<1/8.
$$
For odd $k\ge5$ at those endpoint positions the means of $A,A^2$ are $1/4+1/(4k^2)$ and $1/12+1/(6k^2)$ by summing the progression. Since
$$
 w(a)=a/2-\frac{a(1/2-a)}{1+8a}\le(2a+a^2)/5,
$$
the mean is at most $(2\cdot0.26+0.09)/5=0.122$.

## Three arbitrary orientations

**Lemma.** Let $j\ge5$ and consider three layers with projected pair distances $g_{12},g_{13},g_{23}\le\sqrt3/2$. Then
$$
 \sum_{a<b}g_{ab}^2\ge(12-j)/2 .
$$
Use a layer's coordinate axes as unoriented lines. Two layers have a common coordinate along a given axis of the first if and only if the projection of the second translation lattice onto that axis is integral. Indeed the dual $D_j^*$ consists of integral vectors and vectors with all entries half-integral, by testing $e_i\pm e_k$. A unit vector in it must be a signed coordinate vector when $j\ge5$.

For a pair of layers, work in coordinates of the first, subtract its offset, and take any site of the second. Its squared distance to $D_j$ is at least $2-g_{ab}^2\ge5/4$. Apply the pointwise inequality and average over the closure of the second translation lattice modulo the unit grid, with uniform Haar measure and the prescribed offset. This is legitimate by continuity of the right side. Each coordinate distribution is uniform on the corresponding translated closed circle subgroup, without any independence assumption. Every unshared axis contributes at most $1/8$. Every shared axis contributes at most half the circular distance between the two offsets projected onto that axis.

Let $m$ axes be shared by all three layers and $u$ other axes shared by exactly two. The union of these axes is orthogonal. Indeed any two subsets of size two of three layers intersect, so any two distinct shared axes occur together in a frame. In particular $u\le j-m$. A triply shared axis contributes at most $1/2$ in total, since three circular pair distances sum to at most one by the successive arcs argument. Each doubly shared axis contributes at most $1/4$ in its sharing pair. The number of remaining pair coordinates is $3(j-m)-u$. Consequently
$$
 6-\sum_{a<b} g_{ab}^2
 \le m/2+u/4+(3(j-m)-u)/8\le j/2 .
$$
This proves the lemma.

## Counting and equality on a line

For $9\le j\le11$ put $L=\sqrt{12-j}/2\le\sqrt3/2$. If three occurrences have successive gaps $a,b$ with $a+b\le L$, the lemma gives
$$
 2L^2\le a^2+b^2+(a+b)^2=2(a+b)^2-2ab\le2L^2.
$$
Thus the span is at least $L$, and equality requires $ab=0$. The line has at most $2/L$ occurrences per unit length asymptotically. Each layer has covolume two and uniformly bounded fundamental tile diameter. Counting over aligned cubes then over growing balls gives upper number density $1/L$. If the height multiset is periodic and the density attains the bound, the mean two-step span is exactly $L$, so every two-step span attains equality. All sites are doubled on an equally spaced grid of step $L$. This applies also to periodic packings, since a period with nonzero projection preserves the multiplicity at every height by internal density.

For a matching example at each $kL$ take two parallel layers of shifts $ks,ks+t$, where $t$ is $1/2$ on the first eight coordinates and zero elsewhere, and $s$ is $1/2$ on the first four and last $j-8$ coordinates and zero elsewhere. The within-level difference has squared internal length at least two. Every adjacent-level difference has exactly $j-4$ half-integer coordinates, sufficient since $(j-4)/4+L^2=2$. For $j=11$ two steps give projected length one and internal difference either an odd integer vector modulo $D_j$ or a vector with eight half-integer coordinates. All remaining comparisons are automatic from projected distance.
