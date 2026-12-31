# December 31, 13:19 UTC · Count the sites outside the even lattice

The [full-rank proof](../antipodes.pdf) discards all the rejected labels from the root count. Their behavior at the same vacant lattice points can be controlled. This should allow lower ranks, first fourteen and then twelve.

## The grid

Assume a single residue modulo four for odd squared distances. If $\sqrt2 M$ is inside an even unimodular lattice $U$, use all labels modulo $2N$ in $N=U/\sqrt2$. For the situation here, a power of four for the determinant suffices. For an integral superlattice with square order two-primary discriminant group, take an order two element of integral norm (if exponent two, use linearity of the norm bit). Iterate and if necessary take an even neighbor containing $\sqrt2 M$.

Binary rank $2r$ on the difference lattice means the occupied labels span a subspace with radical of dimension at most $8-r$. Thus the [earlier greedy estimate](../pivot.pdf) still works for their actual fractions $f_i$ relative to $2N$. An independent set has at most $2^{8-r}$ labels for any given incidence word in at most $r$ effective coordinates. Write $F,D$ for the accepted and rejected masses. Group by first accepted neighbor as before. Use the first $s=4,3,3$ prices at $r=6,7,8$. If $D\ge17/8$, then $F+D\le127/8$ by evaluating a convex function of the ordered reciprocal prices at the vertices of a simplex cut by one plane.

## The geometry

Use a maximal singular extension of the accepted labels to define $L$, even unimodular. A site outside it belongs to a coset of $L$ in $\frac12 L$ with integer squared norms. If $p$ is the proportion with denominator 512 of the roots of $L$ on which the associated character is nontrivial, that coset has $512p$ roots of squared norm two and $32-64p$ units of squared norm one. The first count follows by taking the even neighbor corresponding to the character. The second can be checked in coordinates in both models. In particular $0\le p\le1/2$.

At any vacant $z\in L$, let $n$ and $m$ count sites at squared distances two and one. The former have $b$ unpaired directions. Then $n+b/3+16m\le32$ since when $m=1$ the projection on the unit direction gives $n\le8$, and at two units no roots fit. Every root step to a rejected site lacks its opposite. Indeed take an accepted odd neighbor, whose difference with $z$ is in the even lattice, and use the odd residue rule.

Thus an outside site costs at least $512(1-2p/3)$ in the root sum, so at least $2/3$ of an inside site. Additionally the accepted sites have their own missing antipodes, counted as in the full-rank proof. For $r\ge6$ at most four units of mass have no witness bit. In the checkerboard model allow six units since at most one independent character is trivial on the roots. This gives
$$ 3(16-F-D)\ \ge\ \min((F-4)/4,3(F-6)/8)-D . $$
When $D\le17/8$ this suffices for $F+D\le191/12$.

## Remaining determinants

Put $d=2^{2r}\operatorname{covol}(M)^2$. At rank fourteen with even radical parity, $d=0,1\bmod4$, and only 1,4 require geometry by the exact occupancy inequality. With odd parity only $d=1$ needs the grid. At rank twelve the remaining $d$ for even parity should be 5 and 8. At odd parity use the occupancy theorem and its proof at $d=2$ if needed. The objective remains the bound in unrestricted dimension sixteen.
