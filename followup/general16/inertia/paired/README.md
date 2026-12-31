# Two directions and a sharp test through radius five

[Paper](inward.pdf) · [LaTeX](inward.tex) · [Initial plan](plan.md) · [Angular check](moments.py) · [Output](moments.log) · [Transfer check](transfer.py) · [Output](transfer.log)

For unit balls in dimension sixteen the Barnes–Wall density bound holds if the squared lengths below 25 on the support of the limiting diffraction are sufficiently close to integers. The theorem applies to any packing and any sequence of growing balls or cubes along which density and diffraction converge. Equality forces limiting translation laws on the periodic reference patterns. The original packing need not be periodic.

As in the [radius-six proof](../sparse/tolerant.pdf), the tolerance is positive and existential. The first theorem in the paper is a pointwise inequality controlling the excess and the local error by squared Fourier amplitudes from a compact set of forbidden frequencies. It would take another argument to control the right side from density.

## How radius five becomes accessible

* The two spheres of squared radii one and two interact at known angles. Estimate all the harmonic degrees in the cross term at once with a single interpolant on the first sphere. This reduces the constant 174 to $1088/45$.
* For a nonintegral squared frequency try subtracting two different approximate periods of the diffraction. A useful pair must have integral inner product and all three shifts must shorten the frequency. An average transverse moment in a spherical cap gives a supply of candidate pairs. The Fourier transform of the indicator of a unit ball bounds the weight lost to nonintegral products.
* The transfer inequality needs outgoing weight above incoming weight, allowing for the errors of the approximate periods. For probability measures the estimates are $0.077$ versus $0.072$ after the errors. For an invariant measure supported on defects they are $0.115$ versus $0.096$.

The proof depends on [the modular estimates](../frequency.pdf), [the product spectrum and stationary measure arguments](../packets/atomic.pdf) and [the defect measure reduction](../sparse/tolerant.pdf). The [one-sided proof](../sided/sided.pdf) through 36 uses fewer intervals, including some beyond 25. Neither test subsumes the other as stated.

## Reproduction

Use Python 3 with assertions enabled in this directory.

    python -ISB moments.py | diff -u moments.log -
    python -ISB transfer.py | diff -u transfer.log -

The two scripts import code from the parent directory and use only the standard library. The rational checks are described in Section 7. Numerical output for the maxima is for display. Independent review should especially check the normalization in the Bessel sampling step, the dependence of the chosen directions on the outgoing frequency, and the change to a fixed direction set in the infinite invariant measure argument.
