# Odd squared distances and sharp density in dimension sixteen

**[Proof, twelve pages](odd.pdf)** · [Source](odd.tex) · [Contact theorem](../binary.pdf) · [Starting plan](plan.md)

At minimum separation two the sharp upper density $\pi^8/(16\cdot8!)$ holds if squared distances below sixteen are integers and those below ten are even. This allows 11, 13 and 15 together and imposes no conditions at or above sixteen. On $[10,16)$ one can even skip the test for a pair of sites each without contacts. Theorem 2 gives a positive tolerance by compactness, ball stability and the periodic equality list. No value of the tolerance is claimed. In the exact case (7.1) bounds the sum of all contact deficits on finite balls.

In particular this proves the sharp bound for separated subsets of any lattice with integer squared norms avoiding 5, 7 and 9. Inner products can be half-integral. The [11.6 paper](../../shorter/shorter.pdf) excluded 11 at large contact sets and allowed many real distances in other ranges. Neither result implies the other. The lattice packing theorem plays no role here. The restriction below ten is still a major obstacle to a general bound.

**[The next result](../axial/README.md)** permits dropping the extra tests on squared distances of at least ten except for pairs in a common contact set of size above 3900. It uses this paper in its proof.

## How to check it

Run in this directory with Python 3.11 or later and assertions enabled. Use the complete directory layout from the repository or the review archive.

```sh
python -SB replay.py --contact
python -B replay.py --contact --tables --primary
python -B replay.py --earlier --tables --primary
```

The first command uses only the standard library. The second adds the FLINT and Arb checks, tested with python-flint 0.9.0, and a digest comparison using pdftotext. The last includes the [earlier progression papers](../../../../solo16/annulus/weighted/README.md) in place of just the immediate dependencies. It runs checks of older estimates that are superseded in the paper as well. The verification concerns the computations. The arguments in the papers require mathematical review.

* [Three angular polynomials](angular.json) have separate checks using [Arb and Sturm counts](angular.py) and [scaled integers and fractions](angular_cross.py). Compare directly to [the old radial inequalities](../../../../solo16/annulus/wide/wide.pdf). Test continuous intervals both for full lines and for the missing site at an endpoint.
* [The joint shell estimate](shell.json) and the alternate estimate for small sets use [linear reconstruction and Sturm counts](shell.py) and [interpolation and Bernstein bounds](shell_cross.py).
* [The 31 projected kernel rows](energy.json) use [endpoint tests and 3097 sorted triples](energy.py) or [pointwise tests and 13692 ordered triples](energy_cross.py). These use the four order bounds of the contact paper. [Short scalar checks](prices.py) cover all other sizes, including 78 and 79.
* The optional command `python -B replay.py --search` retries all three numerical searches in a temporary directory with NumPy, SciPy, CVXPY and Clarabel. Some fits issue precision warnings. Only the exact comparisons are used as evidence. This command can use eight processes. Different numerical environments may give different fitted tables.

For the comparison beyond squared distance sixteen and the classification and stability arguments see [paired](../../../../solo16/annulus/paired/paired.pdf), [segments](../../../../solo16/annulus/segments/segments.pdf) and [modular](../../../../solo16/modular.pdf).
