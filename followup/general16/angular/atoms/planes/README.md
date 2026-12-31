# Why more directions and higher degrees will have limited effect

[Paper](../ceilings.pdf) · [Basic spherical tests](../README.md) · [The 6999 proof](../../record/README.md) · [Related frame test](../../operator/README.md)

Use the same formal distribution for all tests in each column.
The numbers are **sizes admitted by relaxations**, with no claim
that either size is possible geometrically.

| Test | [6942](fail.json) | [6910](full.json) |
|:---|:---:|:---:|
| Pair consistency and positive Gram determinants | pass | pass |
| All degrees of the spherical three-point inequalities | pass | pass |
| Arbitrary directions in every marked plane | pass | pass |
| Positive bisector with sharp rank allowance | pass | pass |
| Integer charges and all ramps in the proof of 6999 | pass | pass |
| Centered cyclic inequality for degrees 0,1,1 | fails by a factor above 90 | pass |
| Centered cyclic inequalities for all degree triples | fails | pass |

Thus even a perfect optimization with all the charges used in the
6999 proof cannot give a kissing upper bound below 6942 from the
listed linear conditions. The gap between this obstruction and our
upper bound is 57. An extra nonlinear condition detects the failure,
but even that whole family leaves 6910 feasible. This comparison
does not extend to different relaxations or extra geometry.

## Replay

Run `bash check.sh` here, or `bash ../replay.sh` to
include the three basic cases. The integral check requires python-flint.
The other checks use only the Python standard library. The ramp
verifier imports the exact allowance functions of
[the second reader](../../record/independent.py) at the same commit.

* [All real directions](directional.py) · [log](direction.log). The
  endpoint contributions are included. Homogeneity, symmetry and
  subdivision into dyadic intervals give a short check with
  quadratic Bernstein polynomials. Also verifies the discrete
  strengthenings of the positive bisector.
* [Linear ramps](extra.py) · [log](ramps.log). At a given product
  check every charge for which the price can be positive. Empty
  slices can have a zero allowance.
* [Cyclic tests](cyclic.py) · [log](cyclic.log). The test with
  degrees 0,1,1 says that for the sum $p$ of the directions and
  the sum $A$ of projections onto them,
  $|p^\top(A-(N/16)I)p|\le |p|^2\|A-(N/16)I\|_F$. In the second
  example the program checks 133952 degree triples directly with
  controlled rounding and treats all larger degrees analytically.
* [All harmonic degrees by recurrence](../integer.py) · [log](integer.log).
  [Independent integral check](../integral.py) · [log](integral.log).

All array entries are integers. Each orbit weight is added once for
each of six permutations including multiplicities. Repeated-label
terms are determined by the prescribed cardinality. The exact
matrices, cyclic formulas and rounding bounds appear in the paper.
