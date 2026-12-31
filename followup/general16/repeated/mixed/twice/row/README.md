# A large half-integral subset

[Five-page paper](row.pdf) · [LaTeX](row.tex) · [Plan](plan.md) · [Determinant reduction](../even/README.md)

Assume minimum distance two in dimension sixteen. The squared distances $d$ satisfy $2md\in\mathbb Z$ for a fixed odd $m$ and $\sin(\pi d/2)$ has one weak sign throughout, either orientation allowed.

**Theorem 1.** At upper uniform ball density greater than $15999/16000$ of the Barnes–Wall density, some subset with half-integral squared distances has density greater than $39/40$ of the Barnes–Wall density along the same sequence of balls. The subset is the intersection with a translate of a sublattice of odd index in the lattice of differences. This poses a stronger problem than [the large even subset theorem](../../../anchor/README.md) because half-integral squared distances still allow both odd and fractional values.

The determinant reduction permits using the larger grid of half an even unimodular lattice for the projected labels. This removes variable signs in the odd Fourier count. On the other side of the estimate the extensions of even lattices from small layers force larger cliques of short vectors than their determinant alone would guarantee. A single site outside the grid at the final even selection suffices for a separate bound at large indices.

## Checks

Use Python 3.9 or later and the standard library, keeping the [half-integral tables](../../../half) at their relative paths.

~~~sh
set -eo pipefail
python -ISB row.py | diff -u row.log -
python -ISB padded.py | diff -u padded.log -
~~~

The [first check](row.py) uses the recursive price bounds and concavity. The [second](padded.py) uses both padded price lists and outward rounding on a fixed mesh of 6,601 cells. These verify the arithmetic. The research arguments need outside review.
