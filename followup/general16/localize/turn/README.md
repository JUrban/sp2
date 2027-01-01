# Finite unions and whole cells

[Seven-page draft](turn.pdf) · [LaTeX](turn.tex) · [Response to the fourth note](../READER4.md) · [Plan](plan.md)

The [preprint by Brandon Yates](https://doi.org/10.5281/zenodo.25825916), version 2, especially Section 23, motivated the following results. This paper does not assume the three-dimensional claims.

**On the reciprocal grid.** The full unrestricted-occupancy density target on this grid is equivalent to a finite matching problem. Any finite separated set must inject into any fixed Barnes–Wall phase using displacements of length at most $\sqrt3$. Equivalently, its radius-$\sqrt3$ union must have at least 256 grid points per site. The equivalence works with a quantitative contact-deficit term as specified in Theorem 1. Whether the bound holds remains open.

**Contact completions.** For a grid star missing $h$ contacts, there are at most $121h$ positions for additional contacts in the entire grid, even counting mutually incompatible alternatives. The coefficient is sharp. The proof in Section 2 adds an incidence count to [the grid kissing argument](../../sparsegrid/kiss/README.md).

**In continuous space.** Theorem 4 partitions the union up to measure zero in any dimension for $1<R<2$. It handles whole nonsimplicial cells, including at the cutoff. Lemma 5 and (5.4) give the identity for volume, angles and weighted deficits. Formula (5.5) gives a Gaussian integral for the angular fractions of a cell based on a lower-dimensional polytope. The score for the union depends on signs which still need a separate argument. The exact contact deficit must be changed off the grid because small dilations immediately lose all contacts.

## Checks

Build with two passes of pdfLaTeX. The proof is analytic. For ancillary checks run the following with Python 3.10+, NumPy and SciPy.

~~~sh
python3 -B check.py | diff -u check.log -
~~~

[Code](check.py) · [Log](check.log). Every monomial of degrees two and four on the roots and all frame incidences at 4320 contacts are checked with integers. Numerical tests comparing the two-site union and both endpoint angle fractions with direct integrals use dimensions 2, 3, 4, 8, 16, 24. They include bonds longer than $2\sqrt2$ to test the volume formula, which holds beyond the guaranteed midpoint range.
