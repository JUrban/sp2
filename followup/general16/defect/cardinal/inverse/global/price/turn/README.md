# Sharp weighted bounds in varying orientations

[Eight-page draft](turn.pdf) · [LaTeX](turn.tex) · [Plan](plan.md) · [Earlier Hessian bound](../../../elastic/full/README.md) · [Application to the critical cost](../critical/README.md)

Suppose a periodic support of spacing at least one can be matched on each large fixed ball, to sufficient accuracy, to **some** optimum with even squared distances. Allow the model, translation and orientation to change with the ball. We get
$$
      c\sum b_x^2+\sum_x\sum_{y\ne x} b_x b_y C(y-x)
          \ \ge\ 16c\left(\sum b_x\right)^2/V,\qquad c=45/128,
$$
for arbitrary **real** periodic weights. Here $V$ is the period volume. The outer sums take one cell and inner sums take all images. The spacing threshold can be any fixed positive number if the matching tolerance is small enough. The estimates are uniform in the period cell, with existential constants. The sign without matching for nonnegative weights would imply general packing optimality.

1. Continue the labels by overlapping charts. Smoothly interpolate the inverse labels on physical space and prove global inversion by path lifting. Passing to a larger period cell removes rotations from the action of periods on the labels.
2. On the labels use a periodic triangulation. We give a short periodic proof of the required estimates from [geometric rigidity](https://doi.org/10.1002/cpa.10048) using the cofactor identity and half-space Fourier multipliers.
3. The second and fourth moments of departures from one fixed orientation together control the cubic errors. For large changes of a vector the Taylor remainder uses rapid decay at just the two endpoints. Consequently one can apply the Hessian bound of the earlier theorem, even if some contacts turn by large angles.

This is an analytic proof. The previous shell transport and curvature estimates have separate checks. Independent mathematical review is needed.
