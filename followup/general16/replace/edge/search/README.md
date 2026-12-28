# Numerical discovery

This directory reproduces the last search for [the two systems](../factors.json), given two numerical inputs. Neither input is used to check the proof. To run here use

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
python find.py | cmp - ../factors.json
~~~

Python 3.12.3, CVXPY 1.10.0, Clarabel 0.11.1, SciPy 1.18.1 and NumPy 2.5.5 reproduced the final file byte for byte here. Solving in another environment may give different answers.

* The main matrix has one row per polynomial coefficient of the Bernstein comparisons on page 5 of [the paper](../edgecost.pdf). It is estimated from values at Chebyshev points. The objective maximizes the difference between the lower bound on the conflict sum and the cost of the system for squared radius four, with a small trace penalty.
* [profiles.txt](profiles.txt) contains trial rows for the conflict sum. A row is a vector of sums of powers of the positive normalized deficit $(4-s)/4$, starting with exponent zero. In the search, solve linear programs for the angular moments in Section 6, with a mesh in squared cosine for the occupied and vacant lists. Given a trial polynomial, minimize its sum for a few radial values and add the resulting rows. A few rows for particular configurations are included directly in the script. The estimates obtained this way may be optimistic. The exact proof uses different lower bounds, supplied by the two projection tables.
* [seed.json](seed.json) comes from an earlier approximate solution. Its five entries are a subdivision count, a proposed conflict lower bound, the two lists of matrices and the coefficients on powers of the normalized deficit. This input is only a choice of coordinates. A direct unscaled solve can look much better but fail the positivity tests by large amounts. Use eigenvector coordinates with lengths equal to square roots of trial eigenvalues clipped below at 0.0001. Apply the corresponding congruences to the positive semidefinite variables. Rescale rows to equal norms and impose strict margins in the new coordinates.
* Convert the polynomial to powers of the unnormalized deficit and round down at nine decimal places. Round matrix entries at fourteen decimal places and restore symmetry by taking the integer part of each average. The final target 806 leaves room for the interval proofs.

Only the [exact checks](../README.md) are needed to verify the result.
