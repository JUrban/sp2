# Can a local simplex bound be sharp?

[Eight-page proof](cells.pdf) · [LaTeX](cells.tex)

Consider a decomposition into simplices and a bound on each simplex's volume using vertex angles with a uniform coefficient $A$ and corrections at the other faces. Its intended companion is a bound of $A-16$ on the total correction per site, summing over **all** congruent subsets of the packing. For edges this is half the mean weighted degree.

This direct adaptation of a strategy from dimension four fails in dimension sixteen. The theorems use only simplices of circumradius strictly below $\sqrt3$ and two periodic packings for the mean bound. One is a lattice and one is genuinely non-lattice. They give incompatible requirements on $A$ once we also test simplices from a prism.

* Theorem 1 allows arbitrary continuous nonnegative weights on faces of at most 14 vertices. Larger faces may also be used if the weight vanishes for diameter at least $\sqrt8$.
* For edge corrections alone Theorem 2 allows either sign at lengths below $\sqrt8$.

All angles are measured using Euclidean volume fraction. Scores which transfer a deficit across adjacent cells, depend on the surrounding sites, or use a specially chosen triangulation need separate analysis. The result does not establish a density bound.

The proof is self-contained. Optional checks require only Python 3.10+ and the standard library.

```sh
python incidence.py
python check.py
```

The first checks the code and frame incidences by enumeration. The second uses a series with rational remainder bounds to check every angle ratio directly, independently of the monotonicity argument. It gives the stronger incompatible inequalities $A<45.4$ and $A>217$. Saved outputs are in the corresponding log files.
