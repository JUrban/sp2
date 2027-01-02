# Repeating an interface with no periods

**[The new flux argument](flux/README.md)** removes the logarithmic condition in the interface result below. It proves a linear estimate for convergence to a single placement at each end and gives a minimum mismatch cost for changing the orientation. The deterministic estimate in the earlier paper still uses a logarithm.

[Twelve-page paper](wall.pdf) · [TeX](wall.tex) · [Plans](plan.md) · [Small arithmetic checks](check.py) · [The sign question](../README.md)

Consider unit balls in dimension sixteen, with covering radius at most six. A law on the center sets is translation invariant in fifteen directions. There are no assumptions on the orientation of a reference lattice, periodicity or which packing occurs at the two ends of the remaining direction. Let $D$ be disagreement with the periodic even optima in a large fixed window. Assume a finite expected sum of $D$ per unit horizontal area through all heights, with a logarithmic decay condition at the two ends. For instance, any positive moment in height suffices.

The **relative volume per unit area** is defined by summing the calibrated local excesses of volume over sixteen. It is also a signed physical and Fourier integral by [the preceding paper](../README.md). If this relative volume is negative, there is a periodic packing strictly denser than Barnes–Wall. If it is zero with positive disagreement, every uniform linear stability theorem with this mismatch fails even among periodic packings.

This is a way to test an infinite defect by finite periodic problems. It leaves the sign of the relative volume open. The logarithm has an unspecified finite exponent. The [atomic argument](../finite/README.md) needs no such decay on a periodic cylinder.

## How to review

1. **Theorem 5 on page 6** is the large-box alignment step. The total local error in a box of side $R$, divided by $R^{15}$, should vanish a little faster than a fixed power of $1/\log R$. One rotated, translated model then fits the box in measure. Section 2 proves the corresponding result for characters on the translation torus. Check especially the use of parameters and slopes that need not be bounded.
2. **Lemma 4** compares the median orientation with the fitted one. The shorter of two bounds gives a squared increment proportional to error divided by scale. On the top scale one must compare placements directly, since merely chaining median errors may accumulate too much rotation. In (4.4) the contradiction argument lets the exponent grow, then uses a fixed successful exponent to prove convergence.
3. **Section 5** uses two slabs from the same packing. The upper join is by inversion through a site of the upper model, and the lower join uses the lower model. At each end the two original cuts are offset in opposite directions from the corresponding center. This matters when an entire layer would lie on a cut at the center height. Check both the removal count and the unallocated volume from the joins.
4. Run `python3 -ISB check.py` for small checks of the projected phase, skew transformation, exponents and reflected cuts. Neither these checks nor the author's own review verify the geometric argument independently.
