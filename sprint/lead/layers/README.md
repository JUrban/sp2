# Complete D7 layers over the plane in 9D

The [binary theorem](../../a46/hybrid/binary/) implements a modification of the proposed assignment below. It runs the rank rule within radius $3/5$ and keeps extra sectors out to $1/\sqrt2$. This gives the sharp bound and the [equality classification](../../a46/hybrid/binary/equality.md) on the half-grid.

The [perturbation theorem](tolerance.md) extends sharpness to a fixed neighborhood of this class. The ingredients are the [six-point rigidity estimate](pair.md), [companion forcing](companion.md), and a local deficit measure that pays for unmatched triangles and diagonal overlaps. The tolerance is existential. The unrestricted shifted-layer question remains open.

## Further extensions

The [rotation proof](rotation.md) handles independent orientations on a half-grid. Its key is the realization of any four relevant labels by binary words in a single frame, even when the complete collection has no such realization. The [local version](full.md) handles perturbations as well. See the [periodic classification](../../a46/rotated/README.md), including nonparallel examples, and [pair-dependent grids](../../a53/rotation/) for a still weaker hypothesis. The [effective tolerance](../../a60/effective.md) applies to translation conditions in a common frame. A different [continuous version](../../a46/continuous/combined/) uses inequalities on the three sides of local triangles with no common labeling required.

## Original proposal

Normalize separation to $\sqrt2$, and write $R=1/\sqrt2$. Keep the [one-pair graph](../../a46/extended.md) or any graph on projected sites. For a finite family $F$ let $N_z(p)$ consist of sites strictly closer to $z$ than $p$. Keep $z$ for $p$ exactly when

1. $|z-p|\le R$,
2. no element of $N_z(p)$ shares a selected edge with $p$,
3. every pair inside $N_z(p)$ is a selected edge.

Off the finitely many bisectors the resulting cells have multiplicity at most two. Indeed if three survive, the first two in distance order cannot be a selected pair by the second condition at the second, and they must be a selected pair by the third condition at the third. Thus if every cell has area at least one then $|F|\le2\,\mathrm{area}(\bigcup_{p\in F} B(p,R))$. By the [cube count](../../a01/README.md), applying this to all finite subsets of the projections gives upper number density at most one for the full layers.

Deleting the third condition gives the known single-pair theorem when every triple in some open $R$-disk contains a selected edge. The new cells work with any graph at all. The cost of the new condition is confined to wedges cut out by **unselected triangles**. Write $H(p,q)=\{z:|p-z|\ge |q-z|\}$. Start at $B(p,R)$, subtract $H(p,q)$ for each selected pair $pq$, then subtract $H(p,q)\cap H(p,r)$ for every triangle $pqr$ containing no selected edge. Boundaries do not affect area. Along each ray from $p$ the active squared radius is the minimum over the ordinary selected half-plane bounds and all unselected-triangle bounds. The latter bound is the larger of the two squared radial cutoffs, treating a missing cutoff as infinite.

The area lower bound is an open test at this checkpoint. The empty graph alone cannot work by [the two-rank obstruction](../../a07/README.md). First investigate common orientation and the half-grid case. In that case shifts modulo the integer lattice are binary words of length seven, with pairwise projected squares at least $2-h/4$ if their Hamming distance $h$ is positive. Two different sites with the same word have squared distance at least one and at least two when their lifts have the same parity.
