# A seven-dimensional counterexample by hand

**Claim.** There is a saturated periodic packing of unit balls in which one Voronoi cell has volume strictly below 16, even though its center has the 126 standard $E_7$ contacts. This contradicts the pointwise assertion in the [abstract of The Sphere Packing Problem in Dimension 7](https://www.preprints.org/manuscript/202606.1534). The optimal average volume remains open.

Work in the seven-dimensional hyperplane $\sum_{i=1}^8 x_i=0$ of $\mathbb R^8$, initially at separation $\sqrt2$. Take the origin and the following 126 vectors $R$,
$$
 e_i-e_j\quad(i\ne j),\qquad
 \tfrac12(\pm1,\ldots,\pm1)\quad\text{with exactly four plus signs}.
$$
Add one more center
$$
 y=(1,1,-1/3,-1/3,-1/3,-1/3,-1/3,-1/3).
$$

**Separation.** The vectors in $R$ belong to the lattice $\Lambda$ of zero-sum vectors whose coordinates are either all integers or all half-odd-integers. Its nonzero vectors have squared length at least two, by the zero sum in the integer case and the eight half-integer coordinates otherwise. Each $r\in R$ has squared length two. For both types of $r$ one has $\langle y,r\rangle\le4/3=\|y\|^2/2$. Indeed the first type gives a difference of two entries of $y$, and the second gives a sum of four. Thus $\|y-r\|^2\ge2$ and $\|y\|^2=8/3>2$.

**Volume before adding $y$.** The 126 neighbors alone define the lattice Voronoi cell
$$
 P=\{x:\langle x,r\rangle\le1\text{ for every }r\in R\}
$$
inside the hyperplane. To see this, take a nonzero $z\in\Lambda$ outside $R$. Its largest and smallest entries differ by at least two. Otherwise the zero sum forces either the zero vector or four entries of each sign of $1/2$. Thus some $r=e_i-e_j$ satisfies $\langle z,r\rangle\ge2$, and $\|z-r\|^2\le\|z\|^2-2$. Induction now gives $\langle x,z\rangle\le\|z-r\|^2/2+1\le\|z\|^2/2$ throughout $P$.

The integer sublattice has basis $e_i-e_8$ for $1\le i\le7$, of Gram matrix $I+J$ with determinant eight, where $J$ is all ones. It has index two in $\Lambda$. Hence $\operatorname{vol}(P)=\sqrt8/2=\sqrt2$.

**A strict cut.** The point $x=5y/8$ satisfies $\langle x,r\rangle\le5/6<1$ for every $r\in R$, yet $\langle x,y\rangle=5/3>4/3$. An open subset of $P$ therefore disappears on adding $y$. Scaling every coordinate by $\sqrt2$ gives separation two and cell volume strictly below $(\sqrt2)^7\sqrt2=16$.

Repeat the finite pattern with sufficiently large cubic periods in the hyperplane. Add centers on the resulting flat torus until saturated, which terminates by disjoint ball volume. New centers can only shrink the designated cell. This proves the claim. Adding a full symmetric set of cuts gives the [sharp value](root-cells.md) $232/15$ under the same contact hypothesis.
