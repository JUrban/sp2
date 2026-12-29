# Arbitrary movements of shared sites in the signed energy estimate

[Eight-page proof](adjoint.pdf) · [LaTeX](adjoint.tex) · [Underlying proof](../common.pdf) · [Plan](plan.md)

Theorem 1 proves the [signed interpolation inequality](../../README.md) near **any subset** of $D_{16}^+$, including all sixteen cosets of the sampling lattice $X$ together. Here $X$ is any Barnes–Wall lattice of minimum two in $D_{16}^+$. Each site can move independently within a sufficiently small fixed tolerance, under the requirement that the selected final positions have separation at least two. We allow arbitrary real weights. Equality requires the entire weighted support in $X$. This extends the [earlier result](../README.md) to moving shared sites. The sign for all finite separated sets would prove the general density bound. The present grid hypothesis is restrictive and already leads to the sharp density bound by earlier methods.

The proof also gives a sufficient condition for the other even unimodular lattice $E_8\oplus E_8$. Equation (2.1) is verified here on $D_{16}^+$. The [product-grid paper](product/README.md) proves the necessary estimate also for $E_8\oplus E_8$, completing this case. In the reduction the term with coefficient six can be changed to any scalar multiple since the root shell disappears on restriction to $X$.

## Structure of the proof

* At shared sites the variance argument gives no bound on differences of the weights. A matrix on the full lattice pays for a contact moment against **any** residual orthogonal under the root kernel. It also pays for the original sampled gradients.
* In mixed regions, a directed path argument replaces the bound on weight ratios. The graph after orienting by positive longitudinal projections stays strongly connected since the incoming and outgoing degrees agree, by pairs of opposite steps.
* Cells occupied exactly as in the sampling lattice require a different estimate involving the cubic force of [the phase argument](../../phase/phase.pdf). Changes between cell choices are paid for by the jump estimates of [the common-grid paper](../common.pdf).
* The polynomial part uses an angular change of variables, three positive matrices and 103 corrections to the scalar diagonal terms. This proves an inequality on the full continuous frequency torus.

## Independent implementations of the coefficient calculation

Run from this directory. The first uses C++17 and GMP. The second uses Python 3.10+ and python-flint on Linux. Both check [the same short file](trans.txt). They verified the same 2,941,884 cases. They are internal replays. The mathematical reduction needs independent review.

~~~sh
g++ -O3 -std=c++17 -fopenmp check.cc -lgmpxx -lgmp -o /tmp/d16-matrix
OMP_NUM_THREADS=10 /tmp/d16-matrix
python -B differentiate.py --jobs 10
~~~

[Direct checker](check.cc) · [Log](check.log) · [Scalar polynomial checker](differentiate.py) · [Log](differentiate.log)

The first takes explicit derivatives of trigonometric polynomials, reduces by permutations of equal exponents, and uses exact symmetric elimination. The second differentiates scalar coefficients after the change of variables, forms each full matrix, and checks all signs of the characteristic polynomial of its negative.
