# Explicit bounds on changing the contacts

[Draft](korn.pdf) · [LaTeX source](korn.tex) · [Arithmetic checks](check.py) · [Run](check.log)

Start with one of the periodic references in [Theorem 4 of the earlier modular paper](../../solo16/modular.pdf), including its nonlattice cases, and place all its sites in a packing of unit balls. Each reference has 4320 contacts per site, of length two. The change on an edge is measured by the Euclidean norm of the **difference of vectors**, after a common alignment.

* Theorem 1 allows changes up to $1/8$ with arbitrary periodic displacements and a deforming period lattice. After aligning by polar decomposition, the logarithm of the volume ratio bounds a positive multiple of the squared deformation of the periods. For changes strictly below $1/8$, equality forces a rigid motion.
* Theorem 4 allows changes up to $1/10$ with no periodicity on the placement. It proves upper number density at most $1/16$, even when displacement is unbounded relative to every affine map.
* Corollary 6 controls all contact vectors in mean square along any sequence of balls approaching this density.

The input includes a site correspondence to the reference. These results do not give an unrestricted bound at the proposed optimum. The draft states the geometric properties needed from the earlier work, so it can also be read as a result under just those properties. At every vacancy, the local estimate misses a possible skew matrix. A discrete Fourier argument on the ambient lattice controls all those matrices at once.

Run `python -B check.py` with assertions enabled in this directory. The checks enumerate root decompositions, verify the zonal coefficients and the polynomial arithmetic, and exercise the local sum-of-squares identities on twelve sets of integer vectors. The proof itself is analytic and uses no search.
