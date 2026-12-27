# Three incompatible simplices in a single Delaunay cell

[Seven-page paper](starcell.pdf) · [LaTeX](starcell.tex)

Can we prove the proposed density by bounding the volume of each simplex separately, using a fixed vertex coefficient, corrections at its faces, and a companion count over all subsets per site? This paper rules out that strategy under explicit sign and invariance assumptions. It strengthens the [earlier result](../cells/cells.pdf) in four ways.

1. It allows **all face dimensions**, including a term on the full simplex. Nonnegative congruence-invariant weights are allowed. The weights on faces present in every periodic refinement may have either sign.
2. It uses just one periodic example with volume 16 per site. This is a genuine non-lattice packing. Testing only simplices with vertices in one Delaunay cell at a time suffices.
3. No continuity is needed for tests including circumradius $\sqrt3$. With continuous weights, an inequality for all simplices strictly below that radius would also lead to the contradiction.
4. The conclusion persists if the counting bound is relaxed by $10^{-24}$ per site. This small constant gives a separation from sharpness for the method. It has no implication that a denser packing exists.

The central calculation uses three inscribed simplices. The only possible contributions in their scores come from vertices and pairs at distance $\sqrt6$. Dividing by volume and removing two common factors gives three points in a plane which would have to be collinear. One slope is below 0.127 and another exceeds 0.130.

## Exact checks

From this directory use Python 3.10+ and the standard library.

~~~sh
python -B frames.py
python -B angles.py
python -B direct.py
~~~

* [Geometry](frames.py) · [Log](frames.log). Generates 512 displacements in a common empty sphere, verifies the three Gram matrices and determinants, finds other pairs with identical midpoints, and checks an alternative barycenter for a regular triangle.
* [Angle intervals](angles.py) · [Log](angles.log). Uses the divergence theorem recurrence (6.1), Hermite interpolation and rational inequalities.
* [Second moment calculation](direct.py) · [Log](direct.log). Tests every rational moment by polynomial expansion and integrates monomials directly. It also recomputes the interpolation bounds by linear equations. The two calculations share the geometric input and the formulas to be verified.

Neither the theorem nor the numerical separation is a general density bound. The proof uses the freedom to choose different triangulations of the same cell. A test on selected triangulations or one allowing compensation between neighboring simplices would require a different argument.
