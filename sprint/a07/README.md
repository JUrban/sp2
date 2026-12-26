# Planar D7 layers in nine dimensions

At minimum center separation $\sqrt2$ each full $D_7$ layer has covolume two. The sharp goal is upper number density one, or at most two projected sites per unit area. **The unrestricted layer problem remains open.** Here are the results of this investigation.

| Hypotheses | Result |
|---|---|
| Independent rotations and arbitrary shifts | [Upper number density $25/24$](general.md), with two numerical replays |
| Three such layers with all projected gaps below one | [Exact closed convex hull](hull.md) of sorted squared gaps $a\le b\le c$, given by $2(a+b+c)+3c\ge8$ and $c\le1$ |
| Three arbitrary layers | [Sharp diameter $\sqrt{8/9}$ and equality cases](triangle.md), plus a sharp enclosing disk threshold under unit gaps |
| Common lattice, one pair per open radius-$1/\sqrt2$ disk triple with rounding-error sum $S\le9/8$ | [Sharp number density one](wedges.md), [periodic equality and local stability](equality.md) |
| The same triple test with $S\le3/2$, requiring squared projected gaps at least $5/4$ whenever $0<S\le3/2$ | [Sharp number density one](mixed.md). The extra gap condition holds automatically for half-grid shifts |

For the finite checks use the repository's `venv/bin/python` on [frontier.py](frontier.py) and [audit.py](audit.py) for the unconditional estimate, [moment.py](moment.py) for the hull, [check.py](check.py) and [independent.py](independent.py) for the single-pair criterion, [mixed.py](mixed.py) for its variant, and [ranks.py](ranks.py) for the simultaneous rank obstruction below. The proof files specify the arithmetic and dependencies. None of these are formal proof assistant checks.

## Three sites obstruct local coloring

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

## The area clause can fail on a bipartite short-edge graph

Take an equilateral triangle $ABC$ of side one. Attach two exterior isosceles triangles, $AEC$ on $AC$ and $BFC$ on $BC$, with equal sides $\sqrt3/2$. For the fiber shifts use
$$
 t_A=0,\quad t_B=e_1,\quad
 t_C=\tfrac12(1,1,1,1,0,0,0),\quad
 t_E=t_F=\tfrac12(1,1,0,0,1,1,1).
$$
A difference with $k>0$ half-integral coordinates has internal squared distance $k/4$, since any tie corrects parity. The three base edges have internal square one. The four short edges have internal square $5/4$. The other three planar distances exceed $\sqrt2$. For instance in coordinates $A=(-1/2,0),B=(1/2,0),C=(0,\sqrt3/2)$ one has
$$E=(-1/4-\sqrt{3/8},\sqrt3/4+\sqrt{1/8}),\qquad F=(-E_x,E_y).$$
Thus the layers fit and the graph of pairs strictly below one is simply the path $A,E,C,F,B$.

The three indicated triangles all have circumradius below $1/\sqrt2$, respectively $1/\sqrt3$ and $3/(4\sqrt2)$ for the attached triangles. The local coloring theorem requires the short edges to be different. The parity rule on the attached triangles forces $AC$ and $BC$ to be same, and parity on $ABC$ then forces $AB$ to be same. But the base triangle has area $\sqrt3/4<1/2$. This obstructs even a choice of bits made without using any shifts. By widely separated periodization it is also a periodic obstruction.
