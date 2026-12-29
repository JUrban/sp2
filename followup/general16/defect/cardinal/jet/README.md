# Interpolation on the equality patterns

[Proof](jet.pdf) · [LaTeX](jet.tex) · [Motivation](plan.md) · [Numerical test](check.py) · [Log](check.log)

**Theorem 1.** On any periodic even equality packing, prescribe rapidly decreasing values and gradients at all centers. There is a Schwartz function with these data whose Fourier transform vanishes at zero and at every sphere of integral squared radius starting at two if and only if

* the values sum to zero,
* the gradients sum to zero,
* the total first moment of the gradients is symmetric.

These conditions express the infinitesimal effects of translation and rotation and the zero sum on the original packing. The functions constructed sum to zero over **every** periodic even equality packing in every position and orientation. Exponentially decreasing data can be handled with exponentially decreasing functions, including all derivatives. The proof uses the inversion symmetry and contact span in [the modular paper](../../../../solo16/modular.pdf), a new theta quotient in dimension twenty and a finite matrix on the period torus.

Page 7 applies the theorem to comparing two independently placed copies. In the proposed [signed matching test](plan.md), exactly the required values and gradients can be realized using contact edges alone. The unknown is whether the inequalities away from the sample points can be achieved. There is no matching theorem here.

Run `python -B check.py` from this directory with mpmath, NumPy and SciPy for a numerical check of the new angular factor. It integrates the finite contours and compares their Fourier transform with a dimension twenty Hankel transform at two orders of quadrature. The maximum absolute discrepancies were below $2\cdot10^{-16}$. The check is separate from the proof. In a review, particular points to inspect are the shift by one after inversion on page 3, division on the period torus on page 5 and the rank argument at the trivial character on page 6.
