# Four added shells and a limitation of the fourth moment method

[Six-page paper](nine.pdf) · [LaTeX](nine.tex) · [First Fourier pair](../../thick/pair/README.md) · [Concentration bound](../gauge/README.md)

**A positive pair satisfying the earlier wave comparisons simultaneously.** At number density .09484, keep every discrete physical mass, including 6800 contacts. Add spectral masses .170422, 1.188018, 2.843420 and .501579 at squared frequencies 2, 2.1, 2.4 and 2.6. Adjust the first twelve earlier spectral masses by under 0.7% each. Recompute the continuous densities. The example passes all three linear and all three cubic weighted kissing tests. These measures are a relaxation. No packing has been obtained.

The obstruction concerns an interval of wave support $(2.1,2.4)$ and the spatial comparison specified in Section 2. The method uses two successive truncations of a wave. A new weighted sum on nine frequency spheres is very small in physical space. It controls the errors of approximating **every wave on this interval** by functions subject to bounds on spatial sums. It leads to two results.

* **Theorem 2** permits a varying signed kernel and varying profile. The coefficient on the first squared error must be sufficiently large and the absolute integral of its spatial approximation at most 200,000. For the profile in the earlier tests the sufficient coefficient is 7.34 million. The [low frequency test](../levels/README.md) uses 18 billion.
* **Theorem 3** takes the data of that test and removes both restrictions. No choice of the clipping levels and approximations in the method excludes this pair, even allowing arbitrary weights on the interval. The bound required on the spatial sums already costs enough when applied just to periodic subsets of Barnes–Wall. This includes the [Gaussian polynomial consequences](../onepair.pdf) and the [recent comparison](../gauge/spread.pdf) with stronger angular estimates.

In either case, check the sign condition on the angular term in Section 2.1. The proof does not rule out a different angular estimate, an approach to fourth moments without the same clipping costs, or a wider wave.

## Verification

Run the following with assertions and python-flint 0.9.0. All the dependencies are in this tree and in the preceding calculations linked above.

~~~bash
set -eo pipefail
for name in gaps monomials ripple allfields levels
do
    python -B "$name.py" | diff -u "$name.log" -
done
~~~

* [Primary pair verification](gaps.py) · [log](gaps.log). Uses [these integer adjustments](adjust.txt) in units of $10^{-50}$. The continuous densities come from the Jacobi solution.
* [Independent exterior check](monomials.py) · [log](monomials.log). Uses integer shell units and the power basis solver. The finite interval threshold for this input is .001.
* [Interpolation bounds](ripple.py) · [log](ripple.log). Verifies the two endpoint stencils over all radii. Convexity handles every intermediate parameter.
* [Profile and angular constants](allfields.py) · [log](allfields.log).
* [Both clipping regimes](levels.py) · [log](levels.log). Includes an integral lower bound on the positive part of the spatial kernel.

The signed coefficients arose from minimizing the largest absolute value on a radial grid with a penalty for the weighted Euclidean norm. The sizes of the four new shells were chosen by balancing changes of opposite signs in the exterior densities. None of the discovery calculations is needed for the proofs.
