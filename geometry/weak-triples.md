# A three-layer inequality up to unit gaps

**Lemma.** Let $5\le j\le9$. Consider any three disjoint layers of a packing at separation $\sqrt2$, each an independently translated and rotated copy of $D_j$ parallel to a fixed subspace. If all three projected gaps $g_{ab}$ in the orthogonal complement are strictly below one, then
$$
 \sum_{a<b}g_{ab}^2\ge(12-j)/2 .
$$
This strengthens the gap hypothesis available from the [general three-layer calculation](rotated-layers.md) in this range. Equality at a unit gap is deliberately excluded. An odd integral shift has squared distance one and zero coordinatewise rounding errors.

**Proof.** Write $a_i$ for the absolute coordinatewise rounding errors of a point relative to the integer grid, $m=\max a_i$, $Q=\sum a_i^2$, and $D$ for squared distance to $D_j$. When $D>1$,
$$
 1<D\le1-2m+Q,\quad Q\le j m^2,\quad m>2/j.
$$
The first upper bound comes from changing parity at a coordinate of maximum error if needed. Since $Q>2m$ and $m\le1/2$, we have $Q/(2m)\ge Q+1-2m$. Consequently
$$
 D\le\sum_i w(a_i),\qquad w(a)=\min(a/2,9a^2/4).
$$
Indeed $a_i^2/(2m)$ is bounded by both terms.

For a uniform point on a translate of a nontrivial closed subgroup of the circle let $a$ be its distance to zero. Then $\mathbb E w(a)\le1/8$. The full circle and even finite orders follow immediately by antipodal pairing and $w(a)\le a/2$. For odd order $k\ge3$, the nearest point to zero has distance $0\le y\le1/(2k)$. The others have distances $i/k\pm y$ for $1\le i\le(k-1)/2$. The total of $a/2$ over these others is $(k^2-1)/(8k)$. For $k\ge5$, the remaining contribution is at most $9/(16k^2)\le1/(8k)$, as desired. For $k=3$ we need
$$
 w(y)+w(1/3-y)+w(1/3+y)\le3/8,\qquad 0\le y\le1/6.
$$
The left side is convex on each side of its sole interior breakpoint $1/9$. Its values at $0,1/9,1/6$ are $1/3,13/36,3/8$.

For each pair, the squared distances to the first lattice of points of the second are at least $2-g_{ab}^2>1$. Average the inequality for $w$ in the first lattice frame over the closure modulo the integer grid, as in the [three-layer argument](rotated-layers.md). Each unshared coordinate contributes at most $1/8$ by the circle estimate. The dual lattice argument there shows that all other coordinates are shared axes. On those axes use $w(a)\le a/2$. If $m_3$ axes occur in all three frames and $m_2$ occur in exactly two, then $m_3+m_2\le j$ by orthogonality, and each triply shared axis has three circular pair distances summing to at most one. Hence
$$
 6-\sum g_{ab}^2\le m_3/2+m_2/4+
 (3(j-m_3)-m_2)/8\le j/2 .
$$
This proves the lemma, including repeated projected positions.

**Corollary.** Both [disk-integration bounds over a plane](../local/d7-d8-arbitrary-shift-upper-bounds.md) for $j=7,8$ hold with independently rotated layers as well. The same applies to the triple constraint used in the [ten-dimensional exclusion](planar10/README.md).
