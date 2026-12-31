# Can small changes at low frequencies rescue the model?

[Five-page paper](levels.pdf) · [LaTeX](levels.tex) · [Initial question](plan.md) · [New Fourier pairs](aux.json) · [Gauge weights](auxg.json)

**The earlier change at squared frequency .02 no longer works.** The new fourth moment inequality excludes all three positive Fourier pairs from the [previous calculation](../onepair.pdf), including the one which passed both earlier tests even with optimized wave weights. Take any convex combination, discard its spectral mass on $0\le s\le 1.5$ after subtracting the density atom, then add any nonnegative measure of mass at most $10^{-5}$ there. Every such modification still violates the new inequality. This is a test of the inequality even for replacements that would fail other conditions on a Fourier pair.

The number density of the models is .09484 at separation two. Two scores of the normalized spectrum give a **conditional upper bound below .08** for actual packings. Corollary 2 also gives a version in which only an upper bound on the total mass near zero is needed there. Neither is an improvement of the unrestricted upper bound.

The choice of auxiliary functions is simpler than the initial plan. Use translated quadratic gauges to bound the sum of each field across a packing. Jointly fit the fields on the known high spectrum, on an entire interval at low frequency, and under the constraints on the spatial sums. A rough first cap of 42000 leaves room to shape the spectral response, then the second cap of 670 gives control of the fourth moment. Only the constant changes in the squared profile comparison, so the existing angular certificate applies unchanged.

## Reproduction

Use Python with assertions and python-flint 0.9.0. In this directory run

    python -B waves.py | diff -u waves.log -
    python -B score.py | diff -u score.log -
    python -B space.py | diff -u space.log -

* [Physical and frequency bounds](waves.py) · [Output](waves.log). The check covers all locations and all squared frequencies in $[0,1.5]$ by intervals.
* [Score](score.py) · [Output](score.log). Includes the full continuum exterior to squared frequency 9.5 via the Jacobi solution on the physical ball.
* [Spatial evaluation](space.py) · [Output](space.log). Repeats the continuum integral using the spatial kernel and a different representation of the corrections on the two balls.

From the parent directory run `bash verify_pairs.sh` to include the checks of the inputs and prior comparisons. The earlier [angular proof](../profilewave.pdf) and estimates, especially the sampling step, warrant independent review. The new comparison applies a continuous test to the measured intensities directly. It does not need a polynomial minorant on the half-line.
