# A positive tolerance in the sharp radius-six test

**[Fourteen-page proof](tolerant.pdf)** · [Source](tolerant.tex) · [Plan and first audit](plan.md) · [Extra rational check](margin.py)

For packings of unit balls in dimension sixteen the limiting diffraction in a ball of radius **six** may now be supported in small neighborhoods of the spheres of integer squared radius. The sharp upper bound $\pi^8/(16\cdot8!)$ still follows. The radius is explicit. The positive tolerance in squared frequency is existential. The [preceding proof](../packets/README.md) required exact spheres, and the [earlier tolerant test](../../aperture/aperture.pdf) had no specified radius.

**Theorem 1** gives an inequality for every packing with no hypothesis, pointwise. Smooth the counting measure of the centres at a broad scale. Add a positive multiple of the corresponding local deviation from equality patterns, averaged nearby. The result is at most the Barnes–Wall value plus a constant times the averaged square of a filtered counting measure. This filter has Fourier support compactly inside the nonintegral squared frequencies below 36. **Corollary 2** applies it either to distributional support or to limiting diffraction. There is still no proof that an arbitrary denser packing could not have substantial energy in those gaps.

## Review guide

1. Section 2 divides sampling probabilities by the mean local error and deletes the references. This leaves an invariant measure of infinite mass. The local balance is needed to ensure that no lower-density component survives. Restriction to spheres in the sense of distributions alone permits normal derivatives. The extra integration by parts at the end of Section 2 removes them.
2. Sections 3 and 4 compare the first wave at two positions far apart and opposite about an actual site. Inversion about each reference site makes the required convolution transfers legitimate. The remote views become references with the same directions and weights. Their **relative phases** supply a family of frequency shifts with finite squared error at the sites of the original set.
3. Sections 5 and 6 recover a single periodic reference modulo finite mean square error. A finite cover by shifted frequency gaps gives a bound uniform up to the points of a grid. The radial test then has no linear cross term. In that cancellation only the longitudinal displacement differences are known to be absolutely summable.
4. Sections 7 and 8 center the angular and modular calculations at the reference. The same shifts now eliminate all remaining error on noninteger squared frequencies. The last comparison gives a coefficient below .01995 against $7/192$.

The proof depends on the [classification and local comparison](../../../solo16/modular.pdf), [pointwise estimates](../../aperture/aperture.pdf), [radius-six theorem for stationary laws](../packets/atomic.pdf) and [modular tests and scalar estimates](../frequency.pdf), including the references there. See the [earlier guide](../README.md) for links. These drafts need independent review. The checks below cover finite calculations only.

```sh
python -ISB ../angular.py         | diff -u ../angular.log -
python -ISB ../estimates.py       | diff -u ../estimates.log -
python -ISB ../packets/diffuse.py | diff -u ../packets/diffuse.log -
python -ISB margin.py             | diff -u margin.log -
```

Use the directory containing this guide. Only Python's standard library is needed. The comparisons use exact arithmetic.
