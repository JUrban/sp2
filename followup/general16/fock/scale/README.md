# Can one coordinate detect an excess in packing density?

**[Six-page proof](scale.pdf) · [LaTeX](scale.tex)**

Yes. In dimension sixteen group the coordinates into eight complex
pairs. Use the first pair for the diagonal of a matrix. Form a
coherent Gram matrix on **all** the coordinates, take a triangular
factor and conjugate the diagonal by this factor. If there are $N$
sites, first move each one independently and uniformly by at most
$1/N$.

Compare the following two quantities.

* The mean sum of squared absolute values in the strict upper
  triangle.
* The sum for the original diagonal after subtracting its mean.

Take the worst limiting ratio on lists where the second quantity grows
faster than $N\log N$. At scale $1/\sqrt2$ this ratio is exactly the
excess in the optimal density relative to Barnes–Wall. For example, a
worst ratio of $0.01$ would mean the optimum is $1.01$ times Barnes–Wall.
Showing that this ratio vanishes remains **open**.

## What to check

* Theorem 1 works with any number of complex coordinates. At the
  increased metric in Section 3, the input on logarithmic loss comes
  from [the earlier determinant estimate](../fock.pdf) with the
  [assignment and entropy estimates](../displacements.pdf). Only the
  tested weights have to be increased.
* The sharp examples fill very flat ellipsoids. In Section 4, hold
  the shape fixed while increasing the point count. The error from the
  other directions is then bounded in the limit by a constant times
  the aspect ratio. Only after that, send the aspect ratio to zero.
* Proposition 6 explains why minimizing over arbitrary bounded
  movements can give a misleading answer for a single coordinate.
  It does not address minimizing over movements of radius $1/N$.
* Proposition 7 expresses the ratio using a squared commutator.
  Corollary 8 shows that any fixed interval of scale increases
  starting at zero suffices to decide the sharp bound.

One question in [the plan](plan.md) concerns increasing all the
weights at once. The proof uses convexity after including the
diagonal terms, and only needs the second derivative of the
normalized determinant logarithm for a single coordinate.
