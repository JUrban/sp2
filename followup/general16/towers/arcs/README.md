# Arbitrary planar positions over an integer grid

[Seven-page proof](arcs.pdf) · [LaTeX source](arcs.tex) · [Initial idea](../hybrid/arcs.md) · [Fourier experiment that suggested sharpness](../hybrid/plan.md)

At minimum separation two, any packing on $\mathbb Z^{14}\times\mathbb R^2$ has upper center density at most $1/32$. Every site has two arbitrary real coordinates. There is no assumption of full fibers, common heights, a code or periods. Two such arrays with arbitrary independent positions and orientations satisfy the sharp 16D density bound. Two lifts of extended perfect codes separated by the all-half shift give equality. General packings need not lie on such arrays.

The main inequality concerns sites with a binary label of even length $n\ge4$ and a planar position. Hamming distance plus squared planar distance must be at least four. The density per planar area is at most $2^{n-1}/(n+2)$. It is sharp exactly when $n+2$ is a power of two. In those lengths every doubly periodic maximizer comes from an extended perfect code. The local equality argument imposes no periods.

The proof places two sizes of disks on copies of the plane indexed by the edges of the binary cube. It bounds all the overlap incident to a single site. For each fixed pair of indices draw arcs to neighbors changing those two bits or those and one other. They are disjoint. At a single bit only an odd number of others is available. That parity leaves unused area which pays the additional costs of pairs, singletons and repeats. Tightness uses every arc and propagates two perpendicular periods, then a binary code.

## Independent review

In the paper the key checks are the multiplicity table, the factor of two for unused partners in the angular balance, the singleton angular margins and the passage from one connected component to a perfect code. The main inequality uses no external optimality result. Two supplementary Python checks need only the standard library, Python 3.10+ and assertions enabled.

~~~sh
python -ISB constants.py | diff -u constants.log -
python -ISB examples.py | diff -u examples.log -
~~~

The first uses rational bounds for all scalar inequalities in the proof. The second explicitly enumerates the disk incidences for six lengths. It then tests the angular partitions at every word of two linear codes and a nonlinear switched code, using three choices of planar coordinates in each case. Both checks are supplementary to the proof. External mathematical review is pending.
## Small independent transverse movements

[Nine-page stability proof](sheets.pdf) · [LaTeX source](sheets.tex) · [Initial plan](movement.md)

Each center may in addition move independently by a sufficiently small distance in the first fourteen coordinates. The two planar coordinates remain free. The sharp upper center density of one array is still $1/32$, with an $O(R^{15})$ window error. Two independently placed arrays again give the sharp 16D density bound. A periodic maximizer must be a union of two ideal lifts, even if its coloring is not periodic. Nontrivial finite changes within the two sets lose sites. The proof gives existence of a transverse tolerance.

The critical issue is the cost of nearly tangent disks. At each location it suffices to keep a connected graph on all disks present. In particular a diagonal can be dropped wherever the same two corners can be linked via a third. In a fitted square this makes the residual cost quadratic. Separate rigid frames at the individual sites control the planar errors, and summation by parts controls the horizontal errors. This argument uses the sharp disk bound and includes the required infinitesimal rigidity lemma.

The [extra check](movement.py) verifies the horizontal witnesses in each local block system and enumerates every edge plane of the linear and switched examples. In either case 86,016 planes have four regular square corners and 28,672 have one endpoint. It reads the local file `examples.py`.

~~~sh
python -ISB movement.py | diff -u movement.log -
~~~
