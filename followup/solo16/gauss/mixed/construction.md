# A rootless even lattice of determinant 512

Index 15 coordinates by the nonzero elements of $\mathbb F_2^4$.
Let $C$ be the evaluations of all 16 linear forms on this set, and put
\[
 K=\sqrt2 \bigcup_{c\in C}(D_{15}+c/2)
 \quad\text{where}\quad D_{15}=\{z\in\mathbb Z^{15}:\textstyle\sum_i z_i\equiv0\bmod2\}.
\]
The nonzero words all have weight eight. Any two words intersect in an even number of positions, so the union is a lattice. Its squared lengths are even, and its minimum is four, by the minimum of $D_{15}$ and the eight half-integral entries of each translated class. The Gram determinant is $2^{15}(2/16)^2=512$.

Write $\mathbb F_2^4=U\oplus V$ as the sum of two planes. Let $S$ consist of the three nonzero elements in each plane. Take $u=\mathbf1_S/\sqrt2$. Then $2u\in K$, $|u|^2=3$ and $u\cdot K\subset\mathbb Z$, since a linear form is one at zero or two positions in each of the planes. The weight of $\mathbf1_S+c$ modulo two is at least six for every $c\in C$, by the same count. Thus all of $u+K$ has squared length at least three. In dimension sixteen take
\[
      (K\times 2\mathbb Z)\ \cup\ ((u+K)\times(1+2\mathbb Z)).
\]
It is a lattice by the doubling condition. It is even and integral, the minimum is four, and the determinant is $512$ since the extra coordinate of step two and the index-two extension cancel in covolume.
