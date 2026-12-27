# Seven spherical means for contact progressions

[Proof](marks.pdf) · [TeX](marks.tex) · [Table](lines.json)

Proposition 1 improves the control on non-even squared distances under a global condition. Distinct centers at squared distance below 11.75 must have squared distance 4, 6, 8 or 10, and the number of contacts must be at most 4320. The coefficient on the number of contacts without opposites is now 0.725, compared with 1.189 in the [weighted bound](../../solo16/annulus/weighted/weighted.pdf). No assertion about unrestricted optimality follows.

## Checks

From this directory run the following with assertions enabled.

```sh
python3 -B check.py
python3 -B endpoints_cross.py
python3 -B check.py --primary
python3 -B endpoints.py
```

The first two use the standard library. The last two use python-flint. Compare with [cross.log](cross.log), [ends_cross.log](ends_cross.log), [primary.log](primary.log) and [ends.log](ends.log), respectively. The [paired](../../solo16/annulus/paired) angular and progression checks now accept explicit bounds. Both earlier tables give the same four logs each as before. In each call the new table is installed before doing any arithmetic on its coefficients. The two endpoint checks use the [average](../../solo16/annulus/average) and [wide](../../solo16/annulus/wide) routines for upper bounds on a polynomial and lower bounds on a cap integral.

The optional search `python3 -B discover.py` needs NumPy, SciPy, mpmath, CVXPY and Clarabel. It reproduced all the new rows here. Only rows 28 through 37, indexed from zero, changed from the earlier table. Rows below 28 are unused. The seven spherical means came from a linear program in nonnegative weights. Include a constraint for each possible pair of squared lengths on a mesh, then resolve after adding the most violated points. The shift and radius of each mean come from a short discrete list, reducing the last fit to seven variables.

## Role in the proof

In the charge for complete copies a limiting squared length of 16 can come from either a low term or an incoming high term. We initially included both for an upper bound. This failed at closest squared length 10 and slope 2. The calculation now keeps the two one-sided limits separate. The entire progression is even at the exact transition. The second verification treats all relatively open triangles, edges and vertices individually.

Near endpoints a spherical mean centered at the endpoint itself works well for directions nearly perpendicular to the contact. Moving the center backwards along the line covers terms with large negative projection, even though no packing center need exist at the shifted location. The same means are used when the closest site is one step inward. For a given partner the cases are disjoint. They can share the cost of each mean.
