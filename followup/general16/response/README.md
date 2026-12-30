# What density forces on the first ring of neighbors

[Eleven-page proof](response.pdf) · [LaTeX](response.tex) · [Constants](numbers_check.log) · [Applications near Barnes–Wall](../angular/soft/incidence/score/link/README.md) · [Sampled optimizers](../tier/triangle_profile.md)

Use ordered pairs of centers at squared distances $d=4+2x$ with
$0\le x\le1$. Set

$$
p=(1-x)^4,\qquad q=(1-x)(1-1.06x+0.64x^2-0.36x^3)
$$

and set both weights to zero elsewhere. Write $H$ for the mean per
center of $\sum_j p_{ij}$ and $T$ for the mean of
$\sum_{j,k} p_{ij}q_{ik}q_{jk}$. These are weighted neighbor and ordered
triangle counts. At Barnes–Wall, $H=4320$, $T=1209600$ and $T/H=280$.

**Necessary for every packing.** Along growing balls attaining a density
of $r\ge1$ times Barnes–Wall, every joint limit satisfies

$$
H>4064.11+5497.85(r-1),\qquad
T>1179642.5+3138305(r-1),\qquad
T>275.191H+0.207 .
$$

This forces over 97.52% of the Barnes–Wall triangle count. There is no
distance hypothesis. It also forces large finite induced subsets with
many weighted triangles at every site, by deletion in Section 4.

**Conditional upper bound.** If $T\le280H$ along a densest sequence,
the packing density is below $0.0148838999563$, less than 1.011949 times
Barnes–Wall. If in addition $r\ge1$ then $4261.84<H<4349.061$. The table
on page 2 gives the density cost at other values of the mean. Bounding
the mean by 517.4 would improve our [general bound](../tier/README.md).
The [motion theorem](../angular/soft/incidence/score/link/README.md)
uses the same weights and gives the sharp result under an additional
distance rule.

**[Unweighted counts under the same test](near/README.md)**. The mean condition at 280 and density at least Barnes–Wall imply more than 2576 neighbors on average strictly below squared distance 4.1. Run `bash near/replay.sh 6` for the six additional certificates.

**Obstacle.** The 280 inequality at one center is false. A configuration
of 8417 balls achieves 298.27 at one site and over 304.37 if the
triangle payments are split equally. A possible proof using nonnegative
shares depending only on the three sides must assign at least 84.69% of
the payment for squared sides $4,4,16/3$ to the corner between the two
short legs. The question about the mean over the packing remains open.

## Verification

Run `bash check.sh 4` in this directory. The supplied data are
self-contained. I tested with Python 3.12.3, NumPy 2.5.5 and
python-flint 0.9.0. The optional argument controls parallelism in the
second check. [Inputs and hashes](SHA256SUMS).

* [First verifier](verify.py) · [Sign tests](subdivide.py) · [Output](verify.log).
  Explicit polynomial arithmetic, principal minors and interval subdivision.
* [Second verifier](audit.py) · [Output](audit.log). Only the Python
  standard library. Formulas for Laguerre and Gegenbauer polynomials,
  pivot elimination, interpolation on rational grids, alternating Taylor
  bounds and a separate subdivision. Run `python -ISB audit.py`
  for a sequential replay of these comparisons.
* [Numerical consequences](numbers_check.py). Rational comparisons using a
  Machin bound on $\pi$, including the derivative under uniform dilation.
  The printed diagnostic decimals are rounded.
* [Finite construction](construction.py) · [Check](star.py) · [Output](star.log).
  Direct enumeration with integer coordinates in units of one sixth.

## Optional numerical reconstruction

`bash refit.sh 9` creates a temporary directory, runs [search.py](search.py)
and [export.py](export.py), and compares SHA-256 digests with those here.
All 23 files were reproduced byte for byte with the above environment,
SciPy 1.18.1, CVXPY 1.10.0 and Clarabel 0.11.1. Solver versions or hardware
can affect the last bits of the fit. Verification relies only on the saved
integers.

The search arguments are output stem, $M$, Laguerre degree, angular
degree, radial block order, power in $g$, and mode. Mode `density`
fixes $J(0)=1$. The other modes optimize the two directed bounds on $H$,
a lower bound on $T$ or a radial comparison for $H$ alone. The table
and paper give internally checked research claims for independent review.
