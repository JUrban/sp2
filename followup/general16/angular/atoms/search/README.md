# Reconstructing the five formal distributions

[Theorem and independent verification](../README.md) · [Final meshes](mesh.json) · [Search](fit.py) · [Output](run.log)

This is the numerical search for masses on the selected support.
It is optional. From this directory use NumPy, SciPy and Clarabel
with a single BLAS thread.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -uB fit.py
~~~

For just the two models with directional charges append the arguments
`fail full`. Set OUT to a separate directory to save new files.
The stored meshes give the angular products $t$ before rounding and
positive diagonal scales $r$. Each run solves once from scratch for
the masses, discards nonpositive orbits, rounds and compares with
the proof input. All five matched here after rebuilding the programs.
Differences across solver builds are possible. Even positive reported
margins and small numerical residuals can lead to invalid rounded
arrays.

The variables are probabilities for pair types and for unordered
orbits of distinct triples, and one real slack. Impose unit mass,
pair consistency, positive semidefiniteness in the center degrees
1 through 16 and projected degrees 0 through 11 or 12. Maximize the
margin, measured against the identity at the center and the
diagonal with entries $r_i$ on the projected matrices. The
calculation omits types giving almost collinear projections.

For the last two examples we sample directions in the plane,
include caps on numbers of common contacts, and impose different
centered trace equalities. These equalities are **design choices**
for a formal example. They need not hold for codes. In the 6942
example the equality is for degrees 1,1,1 only. In the 6910 example
all degrees up to five with total at most twelve are used, except
for the automatic zero constraints. The analytic tail estimates
and the checks over all directions take place later, independently.

The angular support was chosen in exploratory fits. At each step
one can vary the positions of the atoms, using the derivative of
the conic program at the fitted primal and dual solutions to propose
new positions. The sign of a separation cutoff, an integer cap, or
the positivity of a directional charge can change on such a step.
The best improvements in the constrained fits came from holding
some variables fixed at thresholds, particularly the product $-1/16$.
No global optimality of the support or the masses is claimed.
