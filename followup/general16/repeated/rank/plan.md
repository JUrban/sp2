# Start with two unbounded binary directions

December 31, 23:02 UTC. Seek the sharp bound under one common weak sign in the case of two long, equally scaled binary directions, allowing arbitrarily high powers. Test first the split plane. Use the full difference lattice $M$ with $K=M^*\subseteq M$, $K$ even. Suppose the quadratic form $|x|^2/2\bmod1$ on $G=M/K$ is
$$
                  (a,b)\longmapsto ab/q,\qquad
                  G=(\mathbb Z/q)^2,\quad q=2^m,\quad m\ge4 .
$$
No odd factor for this first step. Contacts through a given center correspond to intervals $[-v_2(a),v_2(b)]$ of choices of a maximal singular subgroup. Their labels are mutually compatible exactly when the intervals meet. This geometric condition could also give a contact proof. First use the [large classes argument](../oddorder/README.md).

Let $v_i$ be $256$ times the occupied fraction of the $K$ label $i$, contributing mass $v_i/q$. Incompatibility means that the squared distance is not even. All sites, including those of zero limiting mass, count in the conflict conditions. The pairing on $K/2K$ has rank fourteen and the radical has dimension two with zero quadratic form, by the elementary divisors. Its pairing with $M$ realizes the binary coordinates of the labels. Hence for incompatible labels
$$
                 v_i v_j\le4\cdot 2^{-c_i-c_j}
$$
where $c_i$ is the rank of the binary differences to incompatible labels. Indeed the projections of occupied differences in the fourteen-space are orthogonal by the common sign. On the radical the allowed shifts at $i$ annihilate all those binary differences. This follows by comparing squared distances modulo four.

**Observation.** All labels of weight greater than one are mutually compatible. A conflicting pair of them must have the same binary residue, and one with $c_i=0$. In the fourteen-space both projected spans have dimension at least seven. If one $c$ is positive that projection has dimension at least eight, impossible. Thus both $c$ vanish. There is an occurring label different in first-coordinate parity, by generation. Compatibility with it forces both of the pair to have the very same second coordinate. This contradiction proves the observation.

By the two phase estimates, labels of weight at most one have total mass at most three. At a putative violation some even unimodular lattice thus carries mass $F>13$. Take a heaviest row among translates, so each exterior class has a compatible subset on this row which is empty or a single character layer of index $k$. At order four or eight, [the single test bound](../anchor/phase/README.md) already gives a contradiction. At larger orders try the sine mass argument and at order two use the size of the compatible layer plus maximality, assigning all order-two costs together. Another option is a single-test bound below thirteen for arbitrary higher order. If this succeeds, seek unequal scales, anisotropic planes and larger ranks.
## Stronger pointwise assertion, 23:06 UTC

In fact every incompatible pair has $v_i v_j\le1$. It suffices to show that if $c_i=0$ then $c_j=2$ on any conflict, since nonzero ranks at both ends already suffice. The pair has equal parity. All occurring labels outside that parity are compatible with $i$. They cannot differ from it in both parity bits. Hence labels differing by $(1,0)$ and by $(0,1)$ exist, by generation. The first agrees exactly with $i$ in the second coordinate and the second agrees exactly in the first. But $j$ differs in *both* coordinates from $i$ and so conflicts with these two labels, proving the assertion.
