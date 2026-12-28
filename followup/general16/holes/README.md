# Arbitrary vacancies in an affine lattice

[Paper](holes.pdf) · [LaTeX source](holes.tex) · [Checks](check.py) · [Run](check.log)

**Theorem 1.** Suppose a packing of unit balls lies within $W$ of a single translate of $AM$, where $M$ is $D_{16}^+$ or $E_8\oplus E_8$ and every singular value of $A$ differs from one by at most $t$. If $\sqrt2\,t+W\le 1/50$, its upper number density is at most $1/16$, with an explicit loss for nonorthogonal $A$. It is enough to match each center to some site. The occupancy is arbitrary and can be aperiodic. The proof of the bound is self-contained.

**Theorem 2.** For periodic displacements we estimate the logarithmic density loss by the squared strain, the shortfall in site count and a mean square of changes on marked contacts. The estimate uses the [discrete Korn argument](../korn/korn.pdf) with errors for missing neighbors. For an incomplete frame, its deficit from 32 occupied neighbors bounds the number of unpaired axes and nonorthogonal pairs. In the exact equality description we use the earlier [classification](../../solo16/modular.pdf) and the periodic rigidity argument.

The global labeling hypothesis differs from that in the [earlier vacancy theorem](../vacancy/vacancy.pdf). The earlier theorem permits the choice of ambient lattice to vary by neighborhood and gives a local disjoint allocation, with existential constants. The present result gives explicit tolerances and can handle macroscopic affine deformation of the lattice.

Run `python -B check.py` with assertions enabled in this directory. The script checks rational bounds on the coefficients, including the 31-neighbor cases, and tests the expansions on eleven sets of integer vectors. The proof does not depend on these tests.
