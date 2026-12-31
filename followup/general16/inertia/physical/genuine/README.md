# One polynomial test that goes beyond Fourier pair identities

[Ten-page proof](../onepair.pdf) · [LaTeX](../onepair.tex) · [Fixed positive Fourier pair](../../thick/pair/README.md) · [Second test and limitations](../filtered/README.md) · [Planning note](plan.md)

At minimum distance two write $\rho$ for number density and take the offset counting measure $\Gamma$ averaged over centres, including the origin. On squared frequencies $s$, let $\beta$ be the image of its Fourier transform less $\rho\delta_0$. For periodic packings the first test is

$$
 \int e^{-\pi^2s/2}P_1(s)\,d\beta(s)
 \le .09487804109699087\cdot57587000.
$$

The [polynomial](polynomial.json) has degree 167. The proof uses a fourth moment, two successive truncations, angular sampling and a comparison over the entire half-line of frequencies. There is also a spatial statement on weighted sums of offsets applying to nonperiodic packings with a boundary allowance. Equation (3.2) of the paper gives a conditional number density below **.0882** from two scores. There is no general density improvement here.

**The test cuts real examples of the pair relaxation.** At number density .09484 there is a positive Fourier pair satisfying the hard core, the contact allowance and three weighted contact bounds. The score above divided by $\rho$ is $58476768.56\ldots$ where the allowance is below $57610099$. The evaluation includes both the atomic and continuous parts at all frequencies. Two computations of this number agree. A much earlier wave argument already separated the example. This time one Gaussian polynomial suffices, so that one can use a single constraint on moments. In contrast the [first approximate spectrum](../continuum/README.md) could be excluded by a much simpler test from the hard core alone.

**How fragile is it?** Keep the same density, all 19 physical shell masses, and the same bounds on short pairs. Add a mass of just $2\cdot10^{-11}$ at squared frequency $.0001$, adjust 12 other spectral weights and solve again for the continuous parts. The first test now holds. A larger change on this line defeats the underlying wave comparison too. A [Gaussian local average](../filtered/README.md) resolves both failures on an entire segment. A second example exposes a remaining obstacle.

Run the complete checks from the parent directory with assertions on and python-flint 0.9.0. This includes the earlier Fourier pair construction.

    bash verify_pairs.sh

The proof reads the rational inputs directly. The old search array and the optional creation mode in the angular input script are unnecessary for verification.
