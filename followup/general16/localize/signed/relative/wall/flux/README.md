# A single crystal at each end

**[Repeating defects of higher codimension](entropy/README.md)** now works under a finite transverse moment of any positive order. The proof uses a separate estimate for small powers of displacements.

**[One crystal on a single large box](box/README.md)** uses the fluxes in a different way to remove the logarithm in the deterministic problem too. It gives a quantitative result at the sharp exponent.

[Seven-page proof](flux.pdf) · [LaTeX](flux.tex) · [Plan](plan.md) · [Periodization details](../wall.pdf) · [Sign question](../../README.md)

**The logarithmic assumption for the wall theorem can be dropped entirely.** Use a packing of separation two and covering radius at most six. Its law is stationary under horizontal translations. For each site measure the disagreement with a fixed finite list of periodic models, in a large fixed ball and with independent choices of orientation and placement. Suppose the expected sum per unit horizontal area is finite through all heights.

* At each end there is a **unique** random placement. At any given height the mean error in comparing to that placement on any fixed window is at most a constant times the tail of the original cost from slightly below that height onward, taking height towards the end. The constant is uniform over horizontal locations. There is no assertion of a uniform bound on the worst site.
* **Changing the orientation** across the interface has a positive minimum cost in total local disagreement, even for arbitrarily small nonzero angles. This concerns disagreement, not the sign of the volume.
* For **dimension sixteen** use all periodic even optima. As in the [original theorem](../README.md), a negative relative volume per area then gives a genuinely denser periodic packing. If there is a nontrivial interface of zero relative volume then uniform linear stability already fails on periodic packings. We have no sign theorem for all such interfaces.
* For stationarity in a subspace of codimension at least two with finite cost per unit volume of that subspace, a single placement works in every transverse direction. The comparison integrates absolute error across an entire slice in (7.1). Repeating the defect at the required precision remains open there in general.

## Where to check the proof

No computations enter. For a reciprocal frequency attach a local phase to each site using its fitted model and its place within the motif. Compare the phases near $x$ and $x+h$. Their local wave vectors $a,b$ have equal norm. Consequently the phase difference is constant in the direction $a+b$. Multiply the absolute chord error by that direction. This gives a vector field with zero divergence. Blending across sites produces an error of the order of the local mismatch at the two ends of the comparison.

In Section 4 the expected vertical flux vanishes at infinity for each **fixed** shift. Integrating back gives an estimate **uniform in** that shift. For the infinite measure version, check integrability before differentiating in distributions. The higher codimension argument uses exactly that extension. This argument bypasses the deterministic box estimate. The two newer proofs above address it separately.

The first version, Git commit `68ecc78e`, used the Helmholtz equation and gave a mean-square comparison. The current flux works directly with absolute error. Rebuild with two passes of pdfLaTeX. The arguments need independent review.
