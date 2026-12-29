# Can removing half a lattice leave space to gain?

29 December 2026, 15:06 UTC. The [signed energy](../../defect/cardinal/bend/README.md) is positive near a copy of the lattice. For larger displacements, first test characters of order two. A necessary condition for a contraction is that whenever all conflicts with a translate lie in one parity class the value of the character transform cannot exceed one. In particular any negative coefficient on the other class gives a counterexample. This leads to an independent geometric problem.

Let $B$ be the Barnes–Wall lattice of minimum separation two. Take any index-two sublattice $H\subset B$. Describe all points of distance at least two from $H$. Are they all of order two modulo $H$? Does any packing containing $H$ have density at most that of $B$? This goes in the opposite direction from the [classification of half-occupied extensions](../../reflectcode/folded/README.md). Here the other centers can initially be anywhere.

Use coordinates $B=\sqrt2(D_{16}+R/2)$ with $R$ the affine code. The character is represented by a vector of the scaled Hamming lattice. Choose coordinates so its label $I$ is nonconstant, integer modulo two. For every $c\in R$, the nearest site with that half-step requires at most one parity correction in each block $I$ and $I^c$.

For a proposed center $\sqrt2 y$, write $s_i=1-4\mathrm{dist}(y_i,\mathbb Z)$. The necessary inequalities from these corrections read
$$
     \sum_i s_i^2\ge 2N(s),\qquad
     N(s)=\max_{c\in R,\,j\in I,\,k\notin I}
        \sum_i (-1)^{c_i}(1-4\mathbf1_{i=j}-4\mathbf1_{i=k})s_i .
$$
If $2N(s)\ge \sum_i |s_i|$, all $s_i$ are ternary. The needed linear certificates passed the exploratory fit for all sign orbits. For a mask which is itself affine one can apply orthogonality in each block of eight separately. For nonaffine masks the strict rows constrain all completions of the ternary word.

Check the discrete consequences, including when some of the coordinates are quarters. Also get an explicit tolerance from the sum of $|s_i|(1-|s_i|)$. Aim for a sharp theorem for arbitrary additional centers if every site of $H$ is within $1/500$ of the actual packing. Consider next what persists if the sublattice is only specified in local windows.
