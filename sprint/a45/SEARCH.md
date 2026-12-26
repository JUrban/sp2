# Finding the rational witnesses

This note describes numerical discovery. The [verifier](verify.py) needs only fixed data, python-flint and NumPy.

## Counts

The unconstrained minimum of the degree-zero quadratic occurs at $\Phi=-A_0^{-1}z$. Its first block suggests roughly 78 radii near 2. Tangent tests gave the smallest rigorous bound when the near count equals 79. For a fixed count $k$, or a fixed marked interval, maximize $C+kr$ or $C+r$ under the respective lower bounds of [section 2](README.md). These are concave quadratic objectives with linear constraints. Change variables by a square root of the positive blocks, re-scale volumes to millionths, and use degree-six Bernstein constraints on a coarse radial and angular subdivision. For the cap term one can use polynomial interpolation during optimization. I used Clarabel and rationalized to 14 decimal places. The certificate uses finer intervals and rigorous Taylor bounds.

A single-mark estimate justifies combining the count and angular tests whenever both apply. In the case with few near neighbors but many middle neighbors, averaging three marks triples the pair allowance at the cost of a small correction for their mutual charges.

## Angles

For the auxiliary polynomial in [section 3](README.md), maximize $\binom{79}2 r-79c$ with the two majorizations there, initially sampled at grid points. This is a linear objective in the entries of positive semidefinite matrices, nonnegative coefficients and one unrestricted scalar. I used Clarabel, scaling the lower off-diagonal entries by $\sqrt{2}$ relative to the diagonal in its matrix cone representation. The search alternated solves with adding constraints near local maxima of the violations, first on finer grids then by subdivision. A small positive diagonal shift before rounding keeps the matrices positive definite. The verified errors include all rounding and discretization losses.

## Cliques

In each row of the projection table in [the clique argument](CLIQUES.md), take the largest possible value of $Nc_j-f_j(1)$ with nonnegative Gegenbauer coefficients through degree 14 and the two upper bounds on $f_j$ on a fine grid. Use $N=79$ initially and the preceding optimum for the next $N$. The three witnesses come from rounding these linear programming solutions and lowering the three constant coefficients by $0.0003$. All required sign and derivative conditions are then checked directly on continuous intervals.

## Joint inequality

The [new certificate](JOINT.md) uses the degree-ten version of the same semidefinite program. I folded the entire pair polynomial and charge into the triple test with weight $1/77$. This reduced the number of active constraints. Grid searches, local maximization around grid peaks and cuts from failed Bernstein tests gave useful trial solutions. During the search I capped the available charge at 20 in the overlap-free range. The verified joint inequality uses the full charge.

The [degree-eleven variant](INTEGER.md) began with the active constraints from the degree-ten solution. Repeating the cuts yielded a stronger witness. Its new clique coefficients use the same linear programming search as before, lowering the constants only as far as necessary for the Bernstein sign tests. The nonedge contribution can be charged directly as a polynomial of the cosine.
