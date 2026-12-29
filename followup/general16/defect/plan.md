# Can very few nonintegral products be hidden across a large star?

December 29, 02:29 UTC. The [four-distance comparison](../directed/README.md) and the [angular fit](../link/README.md) have a recurring difficulty with contact products just above $-2$. In stars with thousands of contacts the sampled model wants about three hundred such products per contact. At that sparsity its numerical feasibility may depend on the distinction between fractional incidence and actual joint geometry. The goal is to get restrictions on these products without assuming where the contacts lie.

## A bound on ordered configurations

Take two ordered lists $x_i,y_i$ of vectors of norms at most $a,b$ in $\mathbb R^d$, with $ab\ge1$. Suppose $x_i\cdot y_j\in\mathbb Z$ for $i<j$ and that no diagonal product becomes an integer under multiplication by $1,\ldots,q-1$. There is no condition below the diagonal. My proposed bound for the length is
$$
 2d+d\log_q(ab).
$$
Project the integer span of the prefix of the first list onto the real span of the suffix of the second. Its image is discrete by integrality. Removing one direction from the suffix costs a factor of at most $b$ in covolume because a lost lattice direction pairs integrally and nontrivially with the removed vector. A new independent generator from the first list costs at most $a$. Otherwise, away from either of these changes of dimension the covolume falls by a factor at least $q$. Check carefully that a projection of unchanged rank has the correct sign even if the dimension of the suffix drops.

For ordinary nonintegral products of contact vectors this gives at most 64 first discoveries in any ordering. For nonintegral products at distance at most $1/8$ from an integer, counting only when all earlier products are integral, the bound is 42. The initial geometric calculation permits real products of any arithmetic type.

## Tests

* Derive a removal theorem by choosing the order randomly on a large matching. Count how many rows can reveal an edge. Extend to nonintegral squared distances by adding two coordinates. In dense separated sets try an exact bound uniform in the window size by starting with bounded, full-dimensional reference simplices.
* Test the lower bound on first discoveries when all vertices have the observed degrees and intersections. Projection onto the sum of two unit directions gives caps for the overlap numbers, but the rough upper bounds from this calculation are high. Test whether adaptive choices of order change the conclusion.
* Pass from exact integrality to real tolerances. An elementary binary subset sum gives a less sharp but stable analogue. Aim to keep as much of the preceding bound as possible.
* This is preliminary work. General packings need not have sparse violations. A conclusion about dense stars with few bad pairs would need to be combined with a way of excluding more numerous violations.
