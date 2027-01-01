# Finite-range version of the two-sheet count

[Seven-page draft](patch8.pdf) · [LaTeX](patch8.tex) · [Numerical inequalities](bounds.py) · [Output](bounds.log) · [Companion proof](../projected8.pdf)

With either index-two horizontal period subgroup of $\sqrt2 E_8$, testing projected distances only **through distance 320** suffices for the sharp 16D density bound. Require the projected squared distances in this range to be integers. No relation between more distant projections is imposed.

The main inequality concerns eight-dimensional multisets with no three occurrences mutually within one. There is a loss of $5\cdot10^{-17}$ per unit volume of a specified neighborhood of the defect set. A defect means that in the ball of radius eight the pattern fails to agree with any superposition of two copies of $E_8$ in a common scaled grid. Two sheets may have different orientations. Noninteger squared distances can also be admitted at a cost of 126 per unit volume of windows of radius 160 containing such pairs.

The proof uses a Gaussian with a hard cutoff and a finite expansion that inverts the root average to order 22 on its interior. The small error of the expansion is paid on a neighborhood of the defects. Exact integrals over period cells remove the error on long stretches without defects, including completely saturated configurations. The [plan](plan.md) records the estimates sought. The cutoff and penalty have plenty of slack.

Run both arithmetic cross-checks using the Python standard library from this directory.

~~~sh
python3 -ISB bounds.py | diff -u bounds.log -
python3 -ISB ../audit.py | diff -u ../audit.log -
~~~

The geometric and analytic arguments are in the papers and should be reviewed independently.
