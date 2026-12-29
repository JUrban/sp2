# Keeping half of Barnes–Wall

[Nine-page proof](half.pdf) · [LaTeX](half.tex) · [Initial question](plan.md) · [Integer certificates](rows.json)

Choose **any** of the 65,535 index-two sublattices $H$ of Barnes–Wall, scaled to minimum distance two. In a unit-ball packing in sixteen dimensions suppose every point of $H$ is within $1/500$ of a center. **Additional centers can be anywhere.** Then the upper density is at most $\pi^8/(16\cdot8!)$. At periodic equality a common translation makes the packing contain $H$ exactly and all squared distances are even. Only this last rigidity assertion uses the earlier [Korn estimate](../../korn/README.md).

The geometric result behind this bound is that all these lattices have covering radius two and every deepest hole $u$ satisfies $2u\in H$. There are three cases.

| Number of sublattices | Deepest-hole cosets modulo $H$ | Positions of the holes |
|---:|---:|---|
| 63,240 | 1 | The omitted half of Barnes–Wall |
| 2,160 | 2 | That half and a translate by a shortest reciprocal vector |
| 135 | 32 | In suitable axes, all half-integer points |

The last case includes nonlinear equality examples. These counts have the same distribution as in the [index-two extension problem](../../reflectcode/folded/README.md). Here the difficulty is excluding insertions at **arbitrary real positions**. The first step on pages 3 and 4 forces a site at distance at least $2-1/500$ to be within $1/40$ of a deepest hole. It uses a sum of sixteen nonnegative defects and two ways to combine parity constraints.

## Reproduction

Run in this directory.

~~~sh
python3 -ISB check.py
python3 -B audit.py
~~~

[First verifier](check.py) · [Log](check.log) · [Second verifier](audit.py) · [Log](audit.log). Both checks use integer arithmetic. The first requires Python 3.10+ and its standard library. The second uses NumPy and ignores the supplied symmetry generators, using all 322,560 affine permutations. Both establish the 110 combinations, the strict cases, and coverage of the signs and masks. The [optional fitter](fit.py) uses SciPy for floating-point searches and recovers exact integers, checked before writing a fresh `rows.json`. The stored integers suffice for the proof.

For human review, especially check the conventions for the two isometric coordinate models on page 2, the ternary equality analysis on pages 4–7, and why each order-two character of the two indicated types yields the stated number of holes. The counting argument has no dependence on the companion theorem about optimality among lattices.
