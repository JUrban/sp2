# Determination by an incomplete set of directions

[Five-page proof](corners.pdf) · [Source](corners.tex) · [Initial moment approach](plan.md) · [Companion projection theorem](../README.md)

Fix any Steiner quadruple system in dimension sixteen. At a center, prescribe all sixteen signings of the indicator of each retained block, with no axis vectors required. Allow up to three arbitrary blocks to be omitted, or any family of omitted blocks meeting each pair of positions at most once. The latter can omit twenty blocks, leaving 1920 prescribed directions.

Then **every other contact** is an axis, a signed block of the system, or a vector of halves. The kissing bound is 4320. The deletion threshold for determining directions is sharp in the first case. Even the loss of just four individual signings from four different blocks can allow a vector outside this list.

Theorem 3 allows movements of the prescribed sites by up to $1/400$ and counts *all* sites at squared distance at most $4.015$, still with the 4320 bound. With no movement it counts through squared distance $4.06$. The proof uses a bound on the norm over the ordered absolute coordinates and a linear estimate for distance from the maximizers.

The [projection theorem](../tetra.pdf) then needs just 2271 contacts with integer projections on thirteen common axes at a site. Together with [the missing-neighbor theorem](../../../round/missing/missing.pdf) this gives a conditional result on density for a whole packing, stated at the end of the paper. The density tolerance there is existential.

## Verification

The vertex calculation in Lemma 5 uses three ordered polytopes with 64, 239 and 108 vertices. The exact maxima are all four in squared norm. [Square systems](vertices.py) uses successive differences and determinants. [Independent clipping](slice.py) instead starts with an ordered simplex, tests common active planes for edges, and computes all new vertices by line intersections. [Examples](examples.py) checks the deletion constructions and the stated numerical tolerances. An early check with movement $1/300$ and squared error $1/100$ failed because that radius would not include all outward movements. The displayed example uses $1/400$ and $3/200$, which the updated check verifies.

With Python 3.10+, standard library only and assertions enabled, run

~~~sh
set -eo pipefail
for f in vertices slice examples; do python -ISB "$f.py" | diff -u "$f.log" -; done
~~~
