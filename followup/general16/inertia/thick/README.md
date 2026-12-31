# A fourth moment test for a band of frequencies

[Seven-page paper](wave.pdf) · [LaTeX](wave.tex) · [Initial plan](plan.md)

**[Comparison with the complete pair test](pair/README.md)** · [Next question for limits of packings](limits/plan.md)

The [earlier Gram test](../frequency.pdf) interpolates on exact shells. This test takes the first group anywhere in the **whole interval** of squared frequencies $[2.22410,2.22494]$. No discreteness inside the interval is used in the estimates, and the number of sites in a period cell is unrestricted. In particular we rule out a model for the [major peaks](../spectrum.log) of the latest numerical relaxation. The test is for periodic packings of unit balls in dimension sixteen.

Assume number density at least 0.0945. Through squared frequency 9.5, put the entire nonzero intensity into the interval above and the ten intervals of width $2\cdot10^{-6}$ specified on page one. The total in the first must be between 7380 and 7388, with a one percent tolerance in the other ten. **This is impossible.** The higher frequencies are arbitrary. The numerical fit has additional small contributions that escape the assumptions. This statement does not lower the unrestricted packing bound.

The fourth moment is taken in physical space. Signed spectral triple products can be large if a spectral mass is split across very close spheres. The test bounds those products by the fourth moment of a wave on the first group. Two approximate pointwise bounds on that wave, using actual separation, give a quadratic inequality in the square root of its fourth moment. The minimum of the quadratic is above 11, while the proof needs only strict positivity.

* The diagnostic (2.6) needs the spectral restriction only through 3.5. The other ten intervals serve to bound explicit error integrals. These integrals can be tried on other spectra.
* The sampling lemma in Section 3 controls the radial errors in the harmonic expansion using angular caps. Estimating all degrees by one common constant was too expensive. The proof also gives a continuous version.
* In Section 4 two autocorrelations on balls nearly coincide, to first order at the first group's central frequency, with opposite signs in the Fourier transform. This gives bounds in both directions. Section 6 uses two polynomial times Gaussian functions to bound the wave in mean square.

## Verification

Run the following with Python 3 and assertions enabled. These scripts require only the standard library. The output shows floating-point summaries of rational checks.

```sh
python -ESB sphere.py | diff -u sphere.log -
python -ESB ball.py   | diff -u ball.log -
python -ESB gauss.py  | diff -u gauss.log -
```

The polynomial data are in [data.py](data.py) and the appendix. The following calculations are separate.

[Sample](sample.py) with NumPy and SciPy gives two finite comparisons in [sample.log](sample.log). The first uses the twelve rounded nodes as zeros in a single-radius angular bound and gives about 12937. The second matches the ordinary pair identities for radial Laguerre polynomials times Gaussians up to degree 70 on two finite grids. This numerical test gives number density above 0.09508. Both comparisons are approximate. No infinite positive pair distribution or packing follows from them.
