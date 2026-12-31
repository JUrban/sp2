# Why the sharp radius-six test also works for nonperiodic packings

**[Proof draft](atomic.pdf)** · [Source](atomic.tex) · [Periodic argument](../frequency.pdf) · [Working notes](plan.md)

Take the squared magnitude of the Fourier sum on the centres in a large window and divide by the window volume. Consider any limit of this measure along the windows used for number density. If the limiting intensity at frequencies of length below **six** lies on spheres of integral squared radius, then the packing obeys the sharp volume fraction bound $\pi^8/(16\cdot8!)$. At equality, a random view in these windows converges subsequentially only to laws concentrated on periodic optimal packings with all squared separations even. This permits sparse defects in the original infinite packing. There is no assumption of isolated peaks or of fixed orientation.

* **Theorem 1** states the test for arbitrary windows that are growing balls or cubes. **Theorem 2** bounds errors above squared frequency eight for stationary ergodic packings. We do not know how to deduce the spectral hypothesis from high density.
* **Theorem 3** works in every dimension for ergodic translation actions. For two bounded fields on single frequency spheres, only discrete frequencies contribute to their product on either extreme sphere of positive radius. The proof uses a harmonic mean value identity and a large ball average. In particular a continuous component of the first shell cannot supply the term needed at the doubled radius in the angular interpolation.
* **Proposition 5** needs no density lower bound. If squared frequency one is absent, intensity at squared frequency two is at most 4320 under integrality through eight. At saturation integrality through nine forces periodicity, and through ten forces integrality everywhere.

In the proof by contradiction for Theorem 2, the fraction of the intensity on squared frequency two lacking an atom at its double is below $1.902\cdot10^{-6}$. The cap estimate still exceeds .034 on the remaining directions. The full estimate uses the penalties at weak doubled atoms as well.

## Checks

From this directory run

```sh
python -ISB ../angular.py   | diff -u ../angular.log -
python -ISB ../estimates.py | diff -u ../estimates.log -
python -ISB diffuse.py      | diff -u diffuse.log -
```

The tests use only the standard library and require assertions. The [additional script](diffuse.py) imports the scalar estimates. All comparisons are rational. Decimal conversions in the output are for display. See the [companion paper](../frequency.pdf) and the [dependency list](../README.md) for the modular inputs. These and the mathematical argument still need review beyond the checks. The first longer approach in [the plan](plan.md) was superseded by the harmonic argument.
