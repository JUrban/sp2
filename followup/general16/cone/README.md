# Projected partners and a shorter distance cutoff

[Proof](cone.pdf) · [Source](cone.tex) · [Supplement on endpoint costs](../marks/marks.pdf) · [Initial plan](plan.md)

With separation two, the draft proves the sharp density bound $\pi^8/(16\cdot8!)$ for packings in which squared distances below **11.80** between distinct centers are restricted to 4, 6, 8 and 10. The argument allows a sufficiently small positive tolerance, with no numerical value claimed for it. For the exact rule, equation (6.1) also bounds the sum of contact deficits inside a ball.

For a **single contact set** we can go down to **11.75**. This gives at most 4320 contacts, antipodality and a spherical 7-design at 4320, and a single unpaired contact at 4319. The contact statement alone does not bound the density. A sparse contact set can occur in a dense packing.

The density hypothesis is global. The [previous paper](../../solo16/annulus/partners/partners.pdf) at 11.86 only tests the additional interval among neighbors of a center with over 3900 contacts. It also provides alternatives involving a weighted count. The two results are complementary. General optimality is open.

## Why project

Take an unpaired contact and look at the contacts on the far side of the origin. A bound on the second moment of their heights discards information about how they fit together. Project them into the 15-dimensional hyperplane perpendicular to the first contact. The possible inner products in that hyperplane now depend on the two heights. Matrices on polynomials of those heights and zonal kernels in dimension 15 give a new bound on their simultaneous contributions. Every constraint on a continuous range is checked on the whole domain.

## Checks

From this directory use Python 3.12 with assertions enabled.

~~~sh
python3 -B replay.py
python3 -B replay.py --primary --tables --earlier
~~~

The first command needs only the Python standard library. The second includes the primary checks with python-flint 0.9.0, PDF digests with pdftotext and a recursive run through the earlier papers. Both commands check the [seven spherical means](../marks/README.md).

| Data | Primary check | Second check |
|---|---|---|
| [Two directions](planes.json) | [height.py with --primary](height.py) · [log](height.log) | [height.py](height.py) · [log](height_cross.log) |
| [Projected caps](kernels.json) | [check.py](check.py) · [log](check.log) | [second.py](second.py) · [log](second.log) |

The two directions use separate implementations from the partners paper. The cap computations use different matrix tests, different representations of the kernel and different subdivisions. All computations here are internal checks. The proof and dependencies still need outside review.

## Discovery

The optional numerical search needs NumPy, SciPy, python-flint, CVXPY and Clarabel. Use one numerical thread. The commands for the planes and the first kernel are

~~~sh
python3 -B height.py --search
python3 -B fit.py trial.json 1875 332 0 2 5 4 6 20 4320
~~~

Each kernel record includes the search arguments in order in its `parameters` field. The first three specify $1000c,100X,H$. Mode 2 tests the contact count. Modes 0 and 1 test energy with the two different shell polynomials. The last five arguments specify degree in each height, maximum projected harmonic degree, subdivision count in each height, numerical margin in billionths and the endpoint in $U$. The search adds constraints on Bernstein coefficients after each solve. Rounding can be sensitive to software and hardware. Use the exact checks to judge any proposed certificate.
