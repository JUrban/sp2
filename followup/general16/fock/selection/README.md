# Can an optimal packing be chosen with finite entropy?

[A further selection at two exact lengths](springs/README.md) gives full rank on every finite patch and a convex reconstruction. A separate construction retains a nonzero bounded equilibrium stress on contacts.

**[Six-page proof](selection.pdf) · [LaTeX](selection.tex)**

Yes, in every dimension. Theorem 1 is a selection theorem. If a
packing denser than Barnes–Wall exists in dimension sixteen, then
one exists with all the following properties simultaneously.

* No finite rearrangement can increase the count. The density is
  uniform over all large cubes and equals the unknown optimum.
* In the contact graph one can mark 16 edge-disjoint spanning
  forests, each with a directed path to infinity from every vertex.
  In the marked subgraph the mean degree is 32. The original graph
  may have far more edges.
* A finite set $S$ of size at least 16 has at least 136 outgoing
  marked edges. Write $q$ for the actual number of outgoing edges.
  At most $q$ of the $16|S|$ coordinates are algebraically
  independent over the rationals. For a cube of side $R$, this
  bound is $O(R^{15})$.
* To distinguish patches to accuracy $\epsilon$, it suffices to
  use $O(R^{16})+O(R^{15})\log(1/\epsilon)$ bits. In particular
  the orbit closure has finite topological entropy.

The paper does not assume lattice optimality or use any numerical
results. It gives no new numerical upper bound. The outstanding
issue is how to exclude a packing with these properties. In
particular, bounded transcendence degree gives no lower bound for
the distance of an inner product to an integer.

## Review

* Page two derives the finite contact conditions. The rooted
  forests follow by expanding one determinant. Page three deals
  with finite replacements that create new exact contacts.
* On page four the limiting contact matrix may be singular.
  Lemmas 4 and 5 keep a polynomial dependence and a bound on
  covering numbers despite this. Their arguments use different
  perturbations of the equations.
* Proposition 6 on page six makes a separate choice of optimal
  packing and gives actual ranks and strictly positive forces on
  finite sets off a sparse set of walls. The selected packing can
  depend on the wall spacing.

[Body force question](../pressure.md) · [Convex selection](outward.md) ·
[Stationary formulation](stationary.md) · [Limits](algebra.md) ·
[Covering numbers](entropy.md) · [One parameter per outgoing edge](edges.md)
