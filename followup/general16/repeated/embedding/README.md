# Integral lattices with large dual minimum

[Six-page paper](extension.pdf) · [LaTeX](extension.tex) · [Exact checks](check.py) · [Output](check.log) · [Working derivation](plan.md)

## Two sharp cutoffs

1. **Rank sixteen.** For every integral Euclidean lattice $C$ of rank at most sixteen with $\min(C^*)\ge2$ in squared length, there is a unimodular lattice of the same rank between $C$ and $C^*$. Rank seventeen already fails, by the index-three enlargement of $A_{17}$. For the proof, embed in three extra dimensions using [Meyer's theorem](https://www.math.purdue.edu/~jlipman/MA598/Serre-Course%20in%20Arithmetic.pdf#page=52). The extra space cannot support the second moment required by the theta series of roots and shadow vectors.
2. **Fifteen translates.** For periodic unit balls in dimension sixteen, suppose $2u\cdot v$ is integral for all reciprocal vectors. Then all squared separations are even integers and the number density is $h/256$ with $1\le h\le16$. When the reciprocal is that of the full period group and contains some vector of nonintegral squared length, $h\le15$ is sharp. When this parity occurs, the packing can be completed to an optimal one.

The last step uses the geometry of the odd unimodular model built from two copies of $D_8$. Rounding coordinates and correcting two parities yields a partial matching between lists of orthogonal sign rows of length eight. Any such matching starting from this model can be filled to eight matches with two translates per match. At that point the full period lattice has changed.

See the [earlier even-case proof](../../dual/README.md), the [equivalent four-site equality condition](../phase/README.md) and [a test on very short visible frequencies](../short/README.md) which also applies without periodicity.

Run `python -ISB check.py | diff -u check.log -` here. The script checks the arithmetic, all maximal lists through the zero word, the half-grid possibilities for the odd model and an explicit example with fifteen translates having exactly the asserted periods. The paper does not need computer calculations. The harmonic theta identities and the completion argument warrant independent review.
