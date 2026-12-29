# Arbitrarily many insertions with an angular test

[Seven-page proof](slots.pdf) · [LaTeX source](slots.tex) · [Change of plan](plan.md) · [Contact coordinates](../tiles/tiles.pdf#page=2)

Keep any subset of the Barnes–Wall lattice $L$ of minimum distance two. Insert other sites $Y$. Assume one of the following properties on **just the inserted sites**.

1. Their translates of the Voronoi cell of $L$ have disjoint interiors.
2. Use a contact as the vertical direction and project $L$ to the horizontal lattice $D$. For any two insertions differing in height by less than two, the horizontal Voronoi cells of $D$ translated to their respective bases must have disjoint interiors.

Both are explicit tests on short pairs. On page 1 they are written as linear inequalities for possible lattice vectors. Every test on a difference $d$ needs only vectors of length at most $|d|$. For instance in case 2 take any collection of columns over one horizontal translate of $D$. The inserted sites can have arbitrary heights spaced at least two in each column. There is no common period or prescribed sequence on the columns. For another example take distinct labels $x\in L$ and use $Y=\{x+u(x)\}$ with $(u(x)-u(y))\cdot(x-y)\ge0$ on each pair of labels. The first test holds with $s=x-y$. This includes arbitrary translations and expansive affine maps with symmetric part at least the identity.

The retained sites and the insertions can all move after these tests, provided the final centers form a unit-ball packing. Let $g$ be the sum of the two maximum movements. The density is at most Barnes–Wall's for $g<2-\sqrt3$ in the first case, or $g<2-\sqrt{31/8}$ in the second.

If only finitely many balls are changed and $g\le1/250$, **every nontrivial change strictly loses balls** under either test. A tie would fix all nearest assignments even under small generic common shifts. Following a second-nearest site forces an infinite sequence of labels unless the displacements are small. A Fourier estimate on the contact triangles then proves rigidity. This argument uses no bound on the number of changes. Removing the tests would suffice to solve the unrestricted problem, which remains open.

The proof is analytic. It uses the elementary transitivity argument of [the preceding paper](../tiles/tiles.pdf#page=2). Check the constants and projections of the 280 common neighbors with the [supplementary script](check.py).

~~~sh
python3 -IS check.py | diff -u check.log -
~~~

The stronger convex hull question for the projection is open here and plays no role in this proof.
