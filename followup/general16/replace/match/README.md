# Matching two close orientations of Barnes–Wall

[Nine-page proof](match.pdf) · [Source](match.tex) · [Original plan](plan.md) · [Convex hull input and finite checks](../hull/README.md)

Let $L$ be Barnes–Wall of minimum two. Fix **any** translation $t$ and a sufficiently small rotation $A$. Take arbitrary subsets of $L$ and $t+AL$ and allow all chosen centers to move a uniformly small distance in any direction. Provided the result is a packing of unit balls, its upper number density is at most $1/16$. The tolerances are positive and independent of the translation. No common periods or lower bounds on occupancy are required.

If only finitely many sites of $L$ change, every nontrivial change under the same restriction **strictly loses sites**, however many are changed. Compare the [5521 theorem](../README.md), which allows placing new sites anywhere.

## Review points

* Theorem 2 is a general lattice statement. The input is strict interior containment in the convex hull of all sites strictly within the allowed radius at every phase except coincidence. The conclusion is a single nonnegative smooth function supported uniformly inside that radius and summing to one on both rotated lattices at all translations. It yields the site count.
* The skew coordinates in Sections 2–3 keep estimates uniform even for rotations fixing a subspace. At the zero phase the central cancellation in Section 5 must be exact. Away from zero, the finite translation identity of Section 6 uses a rational affine basis and a product of positive averages. No integer basis of nearby labels is required.
* For strict loss, a tie would give a finite union of finite components of the positive graph. Section 7 follows a path in a plane of maximum rotation to exclude every vertex far from coincidences. Section 8 then uses the contact design to prove rigidity for small finitely supported displacements.
* This draft has no new numerical step. It relies on the [hull proof](../hull/hull.pdf), including its arithmetic and analytic reductions. The constants for small rotations and motions are existential. General insertions need not lie close to these two copies.
