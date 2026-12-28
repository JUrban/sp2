# Can a subset of near contacts force the bound for the whole packing?

[Eight-page paper](missing.pdf) · [TeX source](missing.tex) · [Plan](plan.md) · [Local rounding theorem](../README.md)

Take a nonempty subset $A$ of the centers of any packing of unit balls in dimension sixteen. At each $x\in A$ ask for 4319 neighbors **in the same subset** with squared distances from $x$ between $4$ and $4+\epsilon$ and mutual products of their vectors from $x$ within $\epsilon$ of integers. There is no test at any other site.

* **Theorem 1.** For sufficiently small positive $\epsilon$ the upper number density of the **entire packing** is at most $1/16$, sharply. No period or common orientation is assumed. The density tolerance is existential. The [explicit tolerances](../round.pdf) are for rounding an individual star.
* **Theorem 2.** For zero error there is a **unique maximal extension** of $A$. All admissible additional sites fit simultaneously. Filling them gives a periodic packing of number density $1/16$ with all squared distances even and 4320 contacts at every site. Conversely take any such packing and remove sites pairwise at graph distance at least three in its contact graph. The remaining set has the required property. Removed sites may be reinserted independently.

## Argument

A missing opposite is predicted at each of 280 adjacent sites. This follows by comparing two centroids with 279 actual neighbors in common. Maximizing a projection on the set of sites making the same prediction then bounds its distance to any specified point. One missing contact line causes a possible exception to the integrality test for vectors of squared length 8, 10, 12 and 14. In Section 3 a count of odd products is divisible by 16 but would have to be 8 modulo 512. Section 4 reaches even squared distances through twelve in the whole packing. This alone gives Theorem 1 by compactness and the [four-distance theorem](../../../solo16/annulus/twelve/README.md).

For Theorem 2, two higher steps at squared lengths 16 and 18 use a half-integral inner product and the 280 neighbors to extend evenness far enough to use reflection at every larger distance. In the resulting lattice, occupied neighbors along root directions force full orthogonal frames, periods, and then the count of contacts at every inserted site. This part uses [Integral kissing configurations, Sections 2–3 and 6](../../../solo16/stars/stars.pdf). The exact result is independent of the four-distance density certificates and the lattice packing theorem.

## Checks

From this directory use Python 3.12 with assertions enabled.

~~~sh
python3 -B check.py
python3 -B ../check.py
(cd ../../../solo16/stars && python3 -B check.py)
(cd ../../../solo16/annulus/twelve && python3 -B replay.py)
~~~

The [new verifier](check.py) uses the standard library. See [check.log](check.log). The last command is needed for the positive-tolerance result. Add the options `--primary --tables` to that command to repeat the second implementation with python-flint and compare tables using pdftotext. The proofs connecting these checks are research drafts for independent review.

The main unresolved question is how to obtain such a subset from high density, or how to bound packings in its absence.
