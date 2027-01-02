# Tests on thin annuli with very few directions

[Eight-page proof](spheres.pdf) · [LaTeX](spheres.tex) · [Plan](plan.md)

If a packing is denser than Barnes–Wall, **every sufficiently distant spherical annulus of a fixed width** contains many displacements between sites with squared length bounded away from even integers, in the upper-frequency sense of page two. The same holds in every rotated copy of any fixed open cap. The first reliable radius may depend on the packing. This follows from the [local theorem on colors](../../defect/color/README.md).

It even suffices to test a predetermined sample of $\lceil (1+\log R)^3\rceil$ balls of fixed radius with centers on the sphere of radius $R$. Rotate the sample arbitrarily, even after seeing the packing. If there are no violations in these tests along any sequence of radii tending to infinity, the sharp density bound follows. There is also a slower version with any number of samples growing faster than $\log R$.

* For a relative density excess $h>0$, there can be **at most $C/h$ dyadic intervals** of radii with a failing lower bound on the violations in even one test. There is a version with the mean local mismatch to the known optima added to the excess. The constants for these estimates are existential.
* A related test uses **all pairwise differences of any infinite sequence** of distinct displacements as the centers of the testing balls. It gives the same sharp implication if violations are absent.
* The [progression theorem](../steps/README.md) has a distinct advantage. A fixed finite number of balls suffices for exact sharpness when their centers are equally spaced along a ray starting at its first step.

## Proof and limitations

Record at each bad site a short pair of vectors whose inner product fails to be almost integral. Reappearance of the same mark forces a violating displacement by taking the alternating sum of four squared lengths. On a period torus the correlation of each mark has nonnegative Fourier coefficients. The negative parts of the spherical multipliers are summable along radii that double. Page six gives a sufficient criterion for a direction sample, with a proof that independent uniform samples from the chosen smooth distribution work with high probability. No random computation enters the theorem.

The ordinary conjecture remains open. This shows the cost of excessive density in terms of other pair counts. We have no general estimate ruling out so many distant violations.
