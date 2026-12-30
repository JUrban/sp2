# Six directions per pair

**[Seven-page proof](six.pdf)** · [Source](six.tex) · [Two-step argument](plan.md) · [Recovering the frame](axes.md)

Choose a graph of short edges on a nonempty subset of a packing of unit balls in sixteen dimensions. At each vertex choose thirteen orthogonal unit directions. Project the incident edge displacements and those incident to the immediate graph neighbors onto them. Each projection should have just two or three signed unit entries and all others zero. At the vertex itself count the edges with two and three such entries as $B$ and $T$.

The inequality $2B+3T\ge3744$ everywhere implies the **sharp density bound for the entire packing**. All tests admit a sufficiently small positive tolerance, with no numerical value claimed. A variant uses two scalar moment conditions on the second steps. Only marked edges are tested, with no prescribed triangles. At zero error every connected component is an integer lift of an extended perfect code. Each vertex has **1344 marked neighbors**, consisting of 288 pairs and 1056 triples. Either test still requires an appropriate graph. High density alone has not been shown to produce one.

## The two main arguments

* **Three continuous coordinates.** For binary labels of length $n\ge5$ and positions in real three-space, require Hamming distance plus squared spatial separation at least four. At any pair of indices at most six pair or triple contacts use both bits. Saturation at every site forces a full extended perfect code lift. Look one edge farther. Four perpendicular directions at an adjacent site force four other contacts at the original site. This determines all the local directions and produces the integer periods.
* **No shared frame supplied.** In dimension sixteen, averaging over signs forces every incident unit cube to be saturated. The second-moment matrix of the marked edge vectors has its smallest eigenspace exactly the thirteen-dimensional horizontal plane. The fourth moment identifies the axes in it. Apply the mixed argument and use the covering radius to locate *all* extra centers. Positive error uses [the local windows theorem](../../../replace/windows/README.md).

## Checks

With Python 3.10+ and assertions enabled, only the standard library is needed. From here run in Bash

~~~sh
set -eo pipefail
python -ISB check.py | diff -u check.log -
(cd ../../../replace/windows && python -ISB check.py | diff -u check.log -)
~~~

The [supplementary check](check.py) verifies the polynomial and arithmetic, then tests two linear codes and a nonlinear code. It checks all choices of free coordinates at each distinct local block system, the second moments at the origin, the slice propagation and the perpendicular witnesses at one site per system in a fixed projection. The first path check mistakenly included purely horizontal steps. It now restricts to the pair and triple steps of the proof. The main proof is analytic. Independent review is welcome.
