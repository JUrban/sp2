# Rounded Voronoi cells of Barnes–Wall

[Thirteen-page paper](tiles.pdf) · [LaTeX source](tiles.tex) · [Starting plan](plan.md)

Let $V$ be the Voronoi cell of the Barnes–Wall lattice of minimum distance two and $B$ the closed unit ball. There is a fixed $\epsilon>0$ such that every convex body
$$
          B\cup (1-\epsilon)V\subseteq K\subseteq V
$$
has **optimal packing density $\mathrm{vol}(K)/16$** among arbitrary packings by congruent copies, allowing different orientations at each site. This includes $(1-t)V+tB$ for the whole interval $0\le t\le\epsilon$. The result does not quantify the interval. Unit balls would be $t=1$.

For sphere packings a separate condition suffices. In every sufficiently large test ball, allow a free choice of orientation for each center and require the smaller cells $(1-\epsilon)V$ placed there to have disjoint interiors. Choices may change between windows. Then the upper number density is at most $1/16$, and a periodic packing with equality must be Barnes–Wall. On page 13 the volume in a fixed enlargement of a finite set is at least 16 per site plus a positive multiple of a local positional error.

There is no reason to assume the auxiliary cells can always be placed. For example, take just two contacts at a center with scalar product $1/2$ between their vectors of length two. At zero shrinkage a placement would require both vectors in the same rotated contact shell, impossible by integrality. Compactness preserves the obstruction for sufficiently small shrinkage. Nonlattice unit-ball examples also exist at the conjectured optimal density.

## Where to review

1. Pages 2–5 show any exact tiling by isometric copies of $V$ forces Barnes–Wall. Check the right-angle exclusion, the absence of facet subdivisions and the compatibility at an edge.
2. Pages 5–8 prove the weighted volume estimate near a full lattice. A short proof that unrestricted infinitesimal motions are trivial uses only contact triangles and polynomial interpolation. The linear volume row then becomes a combination of contact rows, with coefficient $1/135$ on every oriented edge after summing and averaging.
3. Pages 9–10 control the **difference** of the volumes transferred between two true Voronoi regions by the auxiliary cells. Individually these transfers can have order the square root of the local fitting error plus shrinkage. Rotation moves equal volumes across a centrally symmetric facet to first order. Disjointness turns this into a bound of linear order for the difference.
4. Pages 11–13 count the uncovered volume with slowly varying weights and use the net transfer estimate at the transition. The size of the test ball is chosen before the shrinkage parameter. Both are uniform but existential.

The argument is analytic. It adapts the [earlier first-shell proof](../../localcell/first/README.md) and [local volume proof](../../../solo16/modular.pdf), giving the steps used here. It does not invoke lattice optimality or require numerical optimization. For a supplementary exact check on the contact list, moment coefficients, Walsh transformations, angle and volume constants run the following with the Python standard library. The [script](check.py) does not test the analytic arguments.

~~~sh
python3 -IS check.py | diff -u check.log -
~~~
