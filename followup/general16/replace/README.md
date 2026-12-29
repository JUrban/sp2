# Finite changes of Barnes–Wall

[Eight-page proof](replace.pdf) · [LaTeX](replace.tex) · [Starting question](plan.md) · [The comparison argument](comparison.md)

Remove any $m$ unit balls from Barnes–Wall. At $m=5000$ at most **4782** balls can be inserted at genuinely new positions. For every $m$ from one through **5521** the change strictly loses balls once coincidences have been cancelled. The new positions can be arbitrary points of $\mathbb R^{16}$. The same statement holds if the reference packing is any periodic packing of number density $1/16$ in $D_{16}^+$ or $E_8\oplus E_8$, including the nonlattice example on page 1. The proof does not need the companion lattice optimality result or the classification of integral stars.

In the terminology of [Fejes Tóth, Kuperberg and Kuperberg](https://arxiv.org/abs/math/9511225) the reference packings are 5522-saturated. A bound for arbitrarily large changes would prove the general sphere packing conjecture in dimension sixteen. This remains open. See also Kuperberg's [Notions of denseness](https://arxiv.org/abs/math/9908003).

* Page 2 also treats infinitely many changes in components, each with at most 5521 sites on at least one side of the conflict graph. In this case the upper number density is at most $1/16$, with an explicit charge for each inserted site.
* Pages 3–5 explain why the same calculation works simultaneously for the lattice and nonlattice cases. At a vacancy use its frame of 32 nearest neighbors. Conditioning the contact moments at one of these neighbors gives all the needed moments of the 3840 sites at squared distance four from the vacancy.
* The single-site lower bound on page 6 discontinuously loses a positive weight at exact tangency. All endpoints are included in the verification. Pages 7 and 8 give the rational data. The positive definite kernel is a sum of eleven matrix multiples of spherical averages.

[Arbitrarily many changes](edge/README.md) require at least 100.35 touching pairs of deleted balls per genuine insertion. This yields the sharp bound when the deleted sites have at most 200.7 deleted neighbors on average. A variant allows displacement of the retained sites by 0.001 with a maximum degree of 200 among the missing sites.

[Two angular tests](line/README.md) apply only to the insertion list. The second allows arbitrary heights in each column and the sum of movement tolerances can reach 0.004 for strict loss. [Approximate placements of Voronoi cells](tiles/README.md) give sharpness with independent orientations on all sites, including a family of convex bodies with rounded edges.

[Any hyperplane reflection](mirror/README.md) allows a different set of orientations at all relative translations with explicit displacement tolerance $10^{-16}$. The perfect matching is obtained from a tiling of a line.

[Matching two close orientations](match/README.md) removes the cardinality limit when the reference is Barnes–Wall and each insertion lies sufficiently close to it or to a second copy, with an arbitrary translation and a sufficiently small relative rotation. The loss is strict for every nontrivial finite change. [Confinement](hull/README.md) applies to arbitrary insertions without giving the full count.

## Reproduction

Run in this directory with Python 3.10 or later and assertions enabled. Both [coefficient files](data.txt) and [projection intervals](moments.txt) are read as integers. The first four programs need only the standard library.

~~~sh
python -ISB kernel.py
python -SB weight.py
python -ISB geometry.py
python -ISB compare.py
python -B audit.py
~~~

* [kernel.py](kernel.py) · [log](kernel.log) verifies the radial inequalities with rational Taylor bounds through squared distance 100, a Bessel bound after 100, and polynomial tests by Bernstein subdivision. It verifies the final ratio through 5521 deletions. The exact last size 5521 can be checked in the ratio on page 2 and is also tested by the second implementation.
* [weight.py](weight.py) · [log](weight.log) verifies all 28 projection rows by rational inequalities. It imports arithmetic from the first checker.
* [geometry.py](geometry.py) · [log](geometry.log) checks finite parts of the hand proof, and enumerates the 3840 neighbors in the Barnes–Wall example independently.
* [compare.py](compare.py) checks that the coefficients printed in the LaTeX source match the two input files.
* [audit.py](audit.py) · [log](audit.log) uses python-flint. It changes the outer cutoff to 81 and the Taylor order to 102, handles the angular intervals using endpoint values of concave quadratic functions, and tests by isolating polynomial roots. It imports no code from the other programs.

The optional numerical search with NumPy and SciPy is [find.py](find.py) for the spherical averages and [project.py](project.py) for the projection inequalities. Use one BLAS thread. Here the following regenerated the data exactly. Another solver version can select different optima.

~~~sh
python find.py | diff - data.txt
python project.py | diff - moments.txt
~~~

The search is unnecessary for the proof. The checks apply only to the listed finite calculations. This is a research draft for independent mathematical review.
## Any number of changes

The [convex hull theorem](hull/README.md) confines every genuine insertion to the interior of the convex hull of the deletions within distance two of it. Any thin-layer change within width 0.03 gives the sharp upper bound even for shifts of the retained sites by less than $1/400$.
