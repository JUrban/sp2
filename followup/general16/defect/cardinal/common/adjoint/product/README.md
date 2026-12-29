# The signed energy on the product grid

[Five-page paper](product.pdf) · [LaTeX](product.tex) · [Plan](plan.md) · [Main reduction](../adjoint.pdf)

Fix any sampling Barnes–Wall lattice $X\subset E_8\oplus E_8$ of minimum distance two. Start with **any finite subset** of the product grid, move the points by arbitrary sufficiently small amounts keeping mutual separation at least two, and give them arbitrary real weights. Theorem 1 proves nonnegativity of the signed interpolation energy, with equality only if every nonzero weight ends up on $X$. This completes the second case of the [common-grid result with moving shared sites](../README.md). The tolerance is existential. The signed inequality for arbitrary separated sets even with unit weights would suffice for the unrestricted packing bound. We have no such conclusion here.

## The new step

On a single $E_8$ let $\phi,\psi$ be the trigonometric sums on shells of squared norm two and four. Split $k=16+\phi$ and $h=112+14\phi+\psi$ between copies. A lower bound on $h$ as a function of $k$ with just two linear pieces permits a test at three values of a parameter in one factor. The Hessian across factors is supplied by one outer square. The corresponding change in the trace-free correction vanishes once restricted to $X$.

To check the one-factor lemma first select a closest lattice frequency and a direction of maximal projection among the 2160 vectors of square four. Six boxes suffice after folding, and only four steps of the arithmetic-geometric mean inequality on permutation averages are needed. The last of these has weight one. Its initially tested value of one quarter failed after rescaling the middle row in the matrix.

## Replays

From this directory, with C++17 and GMP or with Python 3.10+ and python-flint on Linux, run

~~~sh
g++ -O3 -std=c++17 -fopenmp check.cc -lgmpxx -lgmp -o /tmp/d16-product
OMP_NUM_THREADS=10 /tmp/d16-product
python -B differentiate.py --jobs 10
~~~

[Direct checker](check.cc) · [Log](check.log) · [Independent coefficient implementation](differentiate.py) · [Log](differentiate.log)

The first checker takes derivatives before clearing denominators and uses fraction-free symmetric elimination. It verifies all 16,780,500 matrix tests and the three corresponding scalar estimates. The second takes derivatives on the cleared polynomial coefficients and checks the signs of characteristic polynomials. It also passed all 16,780,500 matrix tests and the scalar estimates. These are internal checks of the finite computation. The analytic proofs still need outside review.
