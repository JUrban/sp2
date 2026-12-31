# A linear inequality on the spectrum of a packing

[Seven-page proof](separation.pdf) · [LaTeX](separation.tex) · [Plan](plan.md) · [Wave estimates](../wave.pdf) · [Positive pair measure](../pair/README.md)

Theorem 1 constructs **one smooth test supported on squared frequencies through 9.5**. Its affine inequality holds for every periodic packing without a spectral hypothesis, whatever its period, number of sites or density. It holds in limits, after taking mixtures and in particular on offset distributions of stationary random packings of intensity at least 0.0945. The part for arbitrary pieces in growing cubes is Corollary 4. It has a boundary error of order one over the side length.

The test strictly separates the entire family of band data in the [wave paper](../README.md) from the closed convex hull of packing spectra in the stated normalization. In particular even sequences of nonperiodic packings cannot approach the [countermodel](../pair/README.md) in both number density and offset measures. That measure passes the ordinary pair relaxation and the scalar 6999 and three taper inequalities.

The proof replaces exact spectral gaps by a penalty for the mass in those gaps. Smooth angular caps and a volume estimate on a period torus control the penalty. The remaining fourth moment cancels by a quadratic bound. The result is a continuous linear test on the spectrum together with an affine term in normalized density. Its size, including a very large coefficient on the gap penalty, is specified in Sections 3 and 5.

## How far does it reach?

On the [twelve major nodes alone](sample.log) in the earlier numerical model the test detects a violation. With all nodes restored **it misses badly**, even before the gap penalty. The quantity $D$ in the Cauchy estimate grows from 8.15 to 304, mainly due to small masses at squared frequencies 8.626, 8.750 and 8.874. All three are close to the largest possible difference. The squared gap error is also above 1.4 with this narrow band. Next optimize the angular polynomial on the whole model and try to replace the uniform bound on the error. The general upper density bound is unchanged.

## Verification

Run the following with assertions enabled in this directory.

```sh
set -eo pipefail
python -ESB constants.py | diff -u constants.log -
(cd .. && for s in sphere ball gauss; do python -ESB "$s.py" | diff -u "$s.log" -; done)
```

These scripts use integer and rational operations and print some floating summaries. The comparison with a pair measure uses [its own independent checks](../pair/README.md#verification). The [numerical diagnostic](sample.py) needs NumPy, SciPy and the [earlier fitted data](../../../tapered/fit.npz) via [spectrum.py](../../spectrum.py) in a full checkout. It is separate from the proof.
