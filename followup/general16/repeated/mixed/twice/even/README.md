# The two unimodular grids for mixed denominators

[Five-page paper](square.pdf) · [LaTeX](square.tex) · [Plan](plan.md) · [First reduction](../README.md)

Assume minimum distance two in dimension sixteen. The squared distances $d$ satisfy $2md\in\mathbb Z$ for a fixed odd $m$, and $\sin(\pi d/2)$ has one weak sign throughout, either orientation allowed.

**Theorem 1.** At upper uniform ball density at least $15999/16000$ of the Barnes–Wall density, every maximal sublattice $N$ of the difference lattice $M$ with half-integral squared lengths has odd index, determinant a power of four, and $2mM\subseteq 2N\subseteq L_0$ with $L_0$ even unimodular. Thus $L_0$ is a copy of $D_{16}^+$ or $E_8\oplus E_8$. A violation would require extra cosets beyond $N$. This does not yet exclude those cosets.

## Key arguments

* When the quadratic bit varies over one projection, putting an extra coordinate one on each neighbor difference lets us cut the neighbor count in half. With or without this ambiguity, the reverse price bound has no exception.
* An even lattice from a layer of odd index $k$ extends across the layer by adjoining a sufficiently large power-of-two multiple of $N$. If the larger lattice has occupied fraction below $1/k$, the smaller one contains a root. This matters at indices three and seven.
* On singular elements the variable signs in the odd Fourier count can be absorbed by negation. At index nine a direct argument gives at most seven relevant projective points in the split ternary four-space. Exhaustive search gives six.

## Verification

Run the following with Python 3.9 or later and the [half-integral tables](../../../half) at their relative paths.

~~~sh
set -eo pipefail
python -ISB reduce.py | diff -u reduce.log -
python -ISB scan.py | diff -u scan.log -
~~~

The [first check](reduce.py) adds the two root bounds to the exact recursion and uses the new price comparison. The [second](scan.py) uses the upward rounded alternative table, both price lists padded to their maximum lengths and 111,538 explicit outer reruns. This is a research proof awaiting review.
