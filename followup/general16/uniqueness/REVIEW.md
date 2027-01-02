# Reviewing the three-point obstruction in dimension 16

**January 2 update.** A [shorter and stronger construction](torus/README.md) now obstructs the Cohn–de Laat–Salmon bounds through six points. The stronger test using arbitrary squares of pair counts remains open in Euclidean space.

[Main draft with complete numerical input](cyclic/triples.pdf) · [Source](cyclic/triples.tex) · [Certificate guide](cyclic/README.md)

## Claim to check

Take minimum separation two. The output of the full Euclidean three-point bound of [Cohn, de Laat and Salmon, Definition 2.2](https://arxiv.org/abs/2206.15373) exceeds **0.0645 in center density**. This leaves a gap of at least **3.2%** above the center density 1/16 of Barnes–Wall. The obstruction allows cancellation between vertices of a triangle and has no range cutoff. It also gives a quantitative result for compact domains.

The proof supplies positive measures for ordered pairs and triples. They give a lower bound on the value of an upper-bound method. There is no constructed packing of this density, and the general optimality problem is open in this work.

## Shortest replay

Unpack the archive if using it. In the directory containing this file, with stock Python 3.10 or later and assertions enabled, run

~~~sh
cd cyclic
python3 -S certificate.py
python3 -S plain.py --workers 4
~~~

Both should report success. The first loads arithmetic functions from the sibling file [allradii/check.py](allradii/check.py). The input is [data.txt](cyclic/data.txt), also printed in Appendix A. No saved matrices or optimization software are required. The commands verify the finite comparisons only. The analytic reductions need separate review.

For a second computation of the integral operators run **python3 operator_check.py --workers 4** in the same directory with NumPy and python-flint installed. This uses a different quadrature order, interval library and angular recurrence. The two programs share the parameter file and the mathematical reduction. Both were written as part of this project. Evaluation by an independent person would be valuable.

## Suggested review order

1. **Sections 1 and 2.** Check the factors in the pair and cyclic signs against Definition 2.2 and equation (2.4) of the cited paper. Verify the cutoff and random translated grid argument in Lemma 2, especially the change of vertex under the common grid shift. The compact-domain corollary can be reviewed separately.
2. **Sections 3 and 5.** Check the Jacobian on the three side lengths when one or more lie on atoms. Confirm the symmetry under changing vertex, the subtraction of the product measure and the weight used for a shell in the radial operator. Verify the convolution identity on the exterior.
3. **Sections 4 and 6.** Check the scalar Fourier enclosure including the tail, the uniform lower bound of 3/20 on the exterior block and the estimate for all harmonic degrees starting at 48. Review [certificate.py](cyclic/certificate.py) alongside the formulas.
4. **Sections 7 and 8.** Check the polynomial approximation, its conversion to operator error by Gauss isometry and the support of the residual on the second interval. The last step has to control the whole exterior, including functions outside the trial space. Match the three integer matrix tests to the Schur complement inequality. The standard-library implementation is [plain.py](cyclic/plain.py).

## Optional context

The [shorter argument](allradii/allradii.pdf) treats Theorem 1.1 at every cutoff with a smaller gap. Its two-shell witness uses the pointwise sign at each vertex. The seven-shell proof above stands on its own. The [four-point tests](four/README.md) show that the simplest attempt to extend its measures fails. The existence of some other fourth-order extension remains a separate question.
