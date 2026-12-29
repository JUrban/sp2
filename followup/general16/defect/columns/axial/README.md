# Sharp density from tests on large contact sets

**[Proof, eleven pages](axial.pdf)** · [Source](axial.tex) · [Plan](plan.md)

At minimum separation two, assume every squared distance below ten is even. At a center with **more than 3900** contacts require only that the squared distances among these contacts are integers. The sharp upper density $\pi^8/(16\cdot8!)$ follows. No lattice, periodicity or global orientation is assumed. The extra test above ten is confined to pairs with a common contact of high degree. In particular it allows 11, 13 and 15 and permits unrelated real squared distances elsewhere.

Theorem 2 allows the [earlier gap and weighted tests](../../shorter/shorter.pdf) as alternatives. The choice can vary independently across centers. The theorem includes an existential tolerance, a stability estimate and the periodic equality list from the [modular paper](../../../../solo16/modular.pdf). This extends both the [11.6 paper](../../shorter/README.md) and [the odd distance paper](../odd/README.md). Nothing in these arguments forces the hypotheses at high density.

## What to check

* [The high angular estimate](axial.pdf#page=3) replaces 41 by 14 using two spherical means for nearby radii and a layer estimate for the remainder. It applies to arbitrary packings. The [Taylor proof](high.py) and [Arb check](high_cross.py) use different variables.
* [The shared witness argument](axial.pdf#page=5) samples a subset of common neighbors. It interpolates dimension and multiplicity costs. The [scalar checks](amount.py) include the 4320 residuals and the small cases.
* [Averages around the line of contacts](axial.pdf#page=6) price two types of endpoint charges with the same [21 shifts](shift.json). The total coefficient is 0.355013. [Direct integration](cylinder.py) uses 232106 pieces. [Fixed caps](section.py) uses concavity on just 10509 rectangles. Both use integers and fractions.
* [The 62 kernel rows](kernels.json) use the positive kernel test from the [contact proof](../binary.pdf) with the two-shell estimate of [the odd distance proof](../odd/odd.pdf). [Endpoint convexity](kernel.py) takes 6089 sorted triples and [the second method](kernel_cross.py) uses 26817 ordered triples. The interval calculation is checked again for each of the 8490 individual branches.

## Replays

Use Python 3.11 or later with assertions enabled in this directory of the repository or the review archive. The first command checks the new calculations with the standard library only. The next adds the second radial calculation with python-flint and uses pdftotext for the coefficient digests. The final one includes the earlier computations and can take several minutes.

```sh
python -SB replay.py
python -B replay.py --primary --tables
python -B replay.py --primary --tables --earlier
```

With `--odd` in place of `--earlier`, include just the two previous binary papers. The optional command `python -B replay.py --search` retries the numerical search scripts with NumPy, SciPy, CVXPY and Clarabel. Some fits have precision warnings and may vary across environments. Only the exact comparisons on the stored data are needed. The replays check calculations. The proofs need independent mathematical review.
