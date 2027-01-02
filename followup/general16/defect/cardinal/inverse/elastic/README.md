# The endpoint energy near Barnes–Wall

[Seven-page draft](elastic.pdf) · [TeX](elastic.tex) · [Plan](plan.md) · [Exact constants](exact.py) · [Output](exact.log)

Take the [signed cardinal function](../../cardinal.pdf). On a periodic configuration of period volume $V$ consider
$$
   \sum_x b_x^2+\lambda\sum_x\sum_{y\ne x} b_x b_y C(y-x)
          \ \ge\ \frac{16}{V}\left(\sum_x b_x\right)^2 .
$$
Use one cell for $x$, all copies for $y$. Expansion and compression at Barnes–Wall force $\lambda=128/45$ if the sign is to hold even without a minimum distance. For a packing with minimum two, any fixed nonnegative coefficient working on all unit weights would imply general optimality. The [free variant fails](../global/free/scans/README.md). The global question on separated sets is open.

**Theorem 1** proves the endpoint inequality on small deformations of Barnes–Wall. Each contact vector can change independently subject to coming from actual positions. There is **no separation requirement**, weights can have either sign, and the same tolerance works on every period cell. The lower bound charges the variance of the weights, changes in the periods and the squared displacement differences along contacts. Sites can be deleted by taking weight zero.

**Theorem 2** gives the infinite-volume version without periods and without bounding absolute displacements. The inequality includes a penalty for the weights differing from one and for the squared lengths of the original contacts changing. The tolerance in both results is existential. The alignment hypothesis on the contact vectors is important.

* Pages 3–4 strengthen the curvature calculation from the [sampling argument](../../bend/README.md). Changing one square completion gives enough for a factor three on the gradient term. A fourth-moment formula handles the macroscopic strain separately. The [scalar checks](exact.py) use only Python's standard library. The radial estimates still rely on the earlier analysis and interval calculations.
* Page 5 expands with no control of individual weights. On pages 6–7, stationary centered increments are approximated by gradients of bounded stationary fields using box averages. Both the average volume and the curvature estimate pass to the limit. The resulting local volume statement uses an asymptotically vanishing relative boundary error.

This is a research proof for independent review. It does not show that a dense packing has the hypothesized labeling.

**Extension.** The [oriented area identity](star/README.md) and [transport proof](full/README.md) now give both theorems near every periodic even optimum in dimension sixteen.
