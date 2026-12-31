# A ball of visible frequencies forces the sharp bound

[Paper](frequency.pdf) · [LaTeX](frequency.tex) · [Angular checks](angular.py) · [Analytic estimates](estimates.py)

**[Two directions lower the squared cutoff to 25](paired/README.md)**. This test permits a positive tolerance near the first 25 spheres and applies to limiting diffraction.

**[Twenty-two gaps suffice](sided/README.md)**. The stable test now leaves all of squared frequencies nine to ten, eleven to twelve and so on unrestricted.

**[A stable test through the same radius](sparse/README.md)**. The support may be close to the spheres of integer squared radius, with an existential positive tolerance. A pointwise estimate gives a price for spectral errors.

**[Extension to arbitrary packing limits](packets/README.md)**. The same sharp test now applies to limiting diffraction with continuous components. At equality the limiting stationary law is supported on periodic packings.

For periodic unit ball packings in dimension sixteen the Barnes–Wall bound follows if all visible frequencies of length at most **six** have integer squared length. The bound is $1/16$ in number density, or $\pi^8/(16\cdot8!)$ as a volume fraction. At equality all visible squared lengths are integral on the entire spectrum, all squared separations are even, and squared frequency one has zero mass. A frequency is visible if its character has nonzero mean on the sites in a period cell. There is no bound on the number of sites in the cell.

This gives an explicit radius for a stronger hypothesis than the finite version of [visible](../visible/README.md). Two further conclusions in the paper help separate the parts of the proof.

* With integrality only through squared length eight, the weighted departures in $(8,36]$ control the infinite tail and any excess density (Theorem 4). Contributions vanish continuously as the squared lengths approach integers on this annulus.
* For **any** probability on a torus, integral visible squared lengths through eight with one absent give total intensity at most 4320 on squared length two. At saturation the doubles of all frequencies on this visible sphere act as periods up to phase. Integrality through nine forces generation of all visible frequencies by this sphere, and through ten forces integrality everywhere (Theorem 2).

The proof uses the character Gram matrix at the **sites**, with complex triple products. A polynomial for the antipode bounds the cost of shifting frequencies. The modular kernel $T$ in Section 3 controls the error by the missing mass on the first spheres. Two inward shifts plus a Gaussian sum with a displaced centre make the resulting estimate close. The modular inputs are the [visible kernel](../visible/visible.pdf), the [cardinal kernel](../defect/cardinal/cardinal.pdf), the [contact kernel](../defect/interpolate/pole.pdf) and the [formulas in band reversal](../defect/interpolate/full/even/quad/reverse/reverse.pdf). No lattice theorem is used. **The unconditional problem stays open.** There is no result forcing the initial spectral restriction from density.

To reproduce the finite checks from this directory run

```sh
python -ISB angular.py | diff -u angular.log -
python -ISB estimates.py | diff -u estimates.log -
```

These use exact integer and rational operations, with floating-point conversions for reporting only. Both the modular formulas and the deduction in the paper require mathematical review in addition to the scripts.

## Background and experiment

The [initial question](plan.md) was whether the low frequency peaks in a [sampled numerical solution](../tapered/README.md) can occur together. Fixing the six rounded peak locations as the only possible nonzero visible squared lengths in their range, through four times the first, gives a ceiling below 4869 against the sampled mass near 7384. Even adding the opposite point difference gives a ceiling below 5526. The checks are at the end of [angular.log](angular.log). The actual peaks have width, and the sampled solution is not required to be a realizable packing. [spectrum.py](spectrum.py) uses the repository, NumPy and SciPy to obtain [its peak data](spectrum.log). These are separate from the proof.

[Exact saturation](continuation.md) · [Tail descent](descent.md) · [Squared length one](one.md) are working notes in discovery order. The paper includes the quantitative improvement using a sine factor and a displaced Gaussian.
