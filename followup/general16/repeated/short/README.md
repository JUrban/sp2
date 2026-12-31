# Recovering a sphere packing from low frequencies

[Five-page paper](short.pdf) · [LaTeX](short.tex) · [Rational check](check.py) · [Output](check.log) · [Plan](plan.md)

## General results

In dimension $d$ let $R=j_{d/2,1}/(2\pi)$ using the first positive Bessel zero. The Fourier transform of the counting measure of any packing of unit balls on any open ball about zero of radius greater than $R$ determines the entire packing. The support there determines all its periods. This also handles two sets whose distinct points in different sets can be arbitrarily close. The key is a sharp gradient inequality on the difference of two smoothed packing measures, using the Bessel example of [Cohn and Elkies](https://arxiv.org/abs/math/0110009), Proposition 6.1.

For stationary packings in dimension at least two the almost sure periods are the translations annihilating the diffraction support in the open ball of radius $R$. This works at the endpoint. There is also a quantitative weighted bound on the mean squared distance back to the packing after a proposed translation, capped at one.

## Dimension sixteen

If $2u\cdot v$ is integral for all pairs of frequencies in the distributional Fourier support below squared length **3.786**, then the packing is periodic and has number density at most $1/16$, by the [embedding theorem](../embedding/README.md). If a frequency there has nonintegral squared length then the sharp bound drops to $15/256$. For limiting diffraction along balls there is a separate theorem with a loss proportional to any atom there of nonintegral squared length. No periodicity of the original set follows from a limit.

This condition tests **angles as well as radii**. The [earlier diffraction test](../../inertia/packets/README.md) uses only radii but goes to squared length 36. Neither is known to follow from density.

Run `python -ISB check.py | diff -u check.log -` here to check that the cutoff is above the required Bessel zero in the specified normalization. The arguments on Fourier support, limiting diffraction and the gradient estimate require mathematical review.
