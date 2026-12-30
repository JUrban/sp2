# Long chords on contact spheres

[Five-page paper](split.pdf) · [LaTeX](split.tex) · [Initial plan](plan.md) · [Payments](prices.md) · [Original band comparison](../README.md) · [Shared contact estimates](../pay/README.md)

On each contact sphere join neighbors at squared distance **at least fourteen** from each other. Consider a packing in the complementary distance bands, possibly with a switch at squared radius at least sixteen. The new test for the sharp upper density examines a pair of centers at squared distance $s$ and all their shared contacts. At what fraction of these contacts does a chain of long chords connect the pair?

* For $6<s<8$ it suffices to have fraction at most $1/24+7(s-6)/40$.
* For $10<s<12$ it suffices to have fraction at most $(s-3)/10$.
* Alternatively a single weighted sum suffices. One can give each component a unit vector mark and use inner products in place of coincidences. The signed inequality (3.1) applies to arbitrary packings. We have no general bound on the new sum.

Proposition 3 concerns **a single contact sphere**. If the components can be colored with at most 23 colors so the pairs in these open bands have different colors, the number of contacts is at most 4320. No estimates on other contact spheres are needed here. There are no assumptions about integrality in the tests.

## Checks

From this directory with Python 3.10+ and python-flint 0.9.0, run

~~~sh
set -eo pipefail
python -ISB exact.py | diff -u exact.log -
python -B tangent.py | diff -u tangent.log -
python -B tangent.py extended | diff -u cross.log -
~~~

[Exact arithmetic](exact.py) tests the two spherical polynomials, roots bounding the cap contributions and the costs on the full real intervals. [Interval arithmetic](tangent.py) encloses the same logarithmic derivative by two series and mesh choices. Its analytic error bounds are those in [Sections 3 and 4 of the shared contacts paper](../pay/shared.pdf), here with tangent point 0.9. The numerical estimates rely only on the first enclosure.
