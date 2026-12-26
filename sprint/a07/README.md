[Sharp single-edge criterion](wedges.md) · [Directed checker](check.py) · [Optimal triangle obstruction](triangle.md) · [Unconditional estimate](general.md) · [Equality and stability](equality.md)

# The first obstruction to local coloring for planar D7 fibers

Work at minimum separation $\sqrt2$ and let all internal translation lattices equal $D_7$. In the [local coloring theorem](../a01/README.md), a triple fitting in an open disk of radius $1/\sqrt2$ must have an even number of different-color pairs. That hypothesis can fail on just three sites, without considering the area test. This is separate from the [obstruction to global coloring](../../local/d7-odd-bond-cycles.md).

Place an equilateral triangle of side $\sqrt{8/9}$ in the plane. Assign its vertices respectively the shifts

$$
 0,\qquad (1/2,1/2,0,0,1/2,1/2,1/3),\qquad
 (0,0,1/2,1/2,1/2,1/2,-1/3).
$$

Each difference has four half-integer coordinates, two integer coordinates and one coordinate at distance $1/3$ from an integer. A rounding tie allows either parity, so each squared internal distance is exactly $1+1/9$. The full layers thus give a packing, including equality on all three projected constraints. Their planar circumradius is $\sqrt{8/27}<1/\sqrt2$. All three edge bits would have to be one. The example can repeat periodically by separating copies by at least $\sqrt2$. It does not contradict the proposed density bound.

## Neither rank suffices even in the four-shift subfamily

There is a single packing and site for which **both** the area where the site is nearest and the area where it is second nearest are strictly below $1/2$. Consequently no fixed nonnegative normalized allocation between the nearest two sites gives each site $1/2$ pointwise. This includes the order-two Voronoi allocation that splits every point equally between its two nearest sites. The statement even allows arbitrary weights for those two ranks as long as they remain constant throughout the plane. It does not exclude global averaging.

Use the [seven-site example](../a01/README.md) with the same labels modulo four and add the two projected points $(u,v),(v,-u)$, both labelled two. The central first-rank area stays at
$$\frac{60108259}{120228360}.$$
Its second-rank area is
$$\frac{81631437007}{163330227060}.$$

Run `venv/bin/python sprint/a07/ranks.py` from the repository root for the exact check. The script verifies all 36 separations. It forms the central cell $W$ and each cell $W_i$ obtained after omitting one other site $i$. They are bounded, as the origin lies strictly inside the convex hull of each list of normals. Enumerating all pairwise intersections of boundary lines and taking the convex hull of feasible intersections reconstructs each polygon. The second-rank set is the disjoint union of $W_i\setminus W$ up to ties, since exactly one other site is closer. This proves both area claims. A sufficiently widely spaced periodic repetition preserves both areas since all the polygons are bounded.
