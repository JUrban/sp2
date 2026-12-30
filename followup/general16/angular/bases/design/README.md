# Recovering a pairing in the 288-point problem

[Sixteen-page proof](design.pdf) · [LaTeX](design.tex) · [Companion proof](../bases.pdf) · [Idea and tests](plan.md) · [Cancellations](summation.md)

Take 288 points in dimension sixteen at minimum separation two. Subtract the centroid and rescale to mean squared radius one. Either hypothesis below suffices for the sharp lower bound **768** on the sum of squared distances to the centroid at original scale.

1. For some partition into pairs the sum of squared norms of the rescaled midpoints is at most $4\cdot10^{-5}$. For example, each original midpoint may be within $1/2000$ of the centroid. This improves the $10^{-10}$ in the earlier result.
2. Sum the squares of the deviations of the normalized squared radii from one. The result is at most $10^{-7}$. Also, the third and fourth moment tensors, summed over the 288 points, are each within $1/100$ of the corresponding uniform spherical tensor of total mass 288 in Frobenius norm. This condition can be checked directly from pair data as on page 16.

The only minimizers under these conditions are nine mutually unbiased orthonormal bases with their negatives scaled to radius $\sqrt{8/3}$ and translated. The [spherical optimality and uniqueness result](https://arxiv.org/abs/2403.16874) of Cohn, de Laat and Leijenhorst identifies a single isometry class. Their theorem assumes that the points are on the sphere. The minimum over all 288 points without further conditions remains open here.

Pages 2–8 find the pairing from low moments. In particular at the target moment or better, each point has a unique partner with normalized product below $-3/5$, and the midpoint sum in part 1 is at most 210 times the radial error sum from part 2. Pages 9–15 then rule out all midpoint movements. The first step on pages 9 and 10 uses the polynomial inequality proved and checked in the [companion directory](../README.md).

## Reproduce

Run Python 3.10+ here with SymPy and NumPy installed, with assertions enabled.

~~~sh
python -B check.py | diff -u check.log -
python -B tensors.py | diff -u tensors.log -
(cd .. && python -ISB check.py | diff -u check.log -)
(cd .. && python -B symbolic.py | diff -u symbolic.log -)
~~~

The [symbolic check](check.py) covers the triangle expansion, scalar inequalities and margins. The [tensor check](tensors.py) verifies the signed sums on arrays unrelated to the optimizer in exact arithmetic. Neither verifies the mathematical argument. The draft awaits independent review.

The two earlier numerical experiments described in the [plan](plan.md) have no role in the proof.
