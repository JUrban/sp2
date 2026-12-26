# Local rigidity of incomplete stars and regular triangles

Use minimum separation $\sqrt2$, and write $R$ for the roots at that normalization. All bounds below concern the **entire packing** under the indicated local hypotheses. The number density bounds are $1/2,1/\sqrt3,1/\sqrt2$ respectively. They are attained by the root lattices, with no other periodic equality case up to isometry.

## Incomplete stars

At every site of any nonempty subset, choose an orientation and find the required number of distinct other sites of that subset within the stated tolerance of the corresponding root positions. No condition is imposed on the rest of the packing beyond separation.

| Result | $D_5$ | $E_6$ | $E_7$ |
|---|---:|---:|---:|
| [Minimum count forcing lattice containment at zero tolerance](sharp.md) | 38 of 40 | 68 of 72 | 121 of 126 |
| [Sufficient count for sharp density at tolerance $10^{-31}$](explicit.md) | 38 | 68 | 121 |
| [Sufficient count for sharp density at some uniform positive tolerance](extension.md) | 36 | 66 | 118 |

The first row combines [the prior sufficiency proof](../../geometry/incomplete.md) with the new saturated periodic counterexamples. The last row improves the sufficient counts by two, two and three. The minimum counts for the density result are open. At the last row's counts the selected subset still lies on the lattice at zero tolerance, while unselected sites can be off it. The proof assigns off-lattice sites to distinct nearest lattice positions and proves a nearby position must remain unused. This creates a gain in the [local volume estimate](volume.md) that persists under sufficiently small perturbations.

## Regular stars and defects

At zero tolerance a regular site has the full root star. Count only contacts between defects in the defect degree. The seed is a set of pairwise touching regular sites. Each table entry is a sufficient upper limit on the defect degree for lattice containment.

| Seed | $D_5$ | $E_6$ | $E_7$ |
|---|---:|---:|---:|
| [One site](../../geometry/crystallization.md) | 11 | 19 | 31 |
| [Edge](../../geometry/crystallization.md) | 16 | 28 | 46 |
| [Triangle](triangle.md) | 17 | 33 | 55 |

The first two rows are previous sharp containment theorems. The new triangle row is sharp in dimensions six and seven, with failure even in saturated periodic examples at degrees 34 and 56. In dimension five the triangle examples give failure at 20, leaving degrees 18 and 19 unresolved.

For positive tolerance replace touching by distance at most $3/2$ in the seed and in counting defect neighbors, and use the same tolerance on each full star. The sharp density conclusion holds at [tolerance $10^{-36}$](explicit.md) for the first two rows, and at [some uniform positive tolerance](triangle.md) for the third.

## Near equality

[The deficit estimate](average.md) controls the average full-star error over all sites, including sites outside the selected subset. It also gives uniqueness up to isometry almost surely for stationary packings attaining the bound.

## Checks

From the repository root with the supplied environment, replay sequentially using

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.
for test in sharp gaps rigid extension triangle
do
    venv/bin/python "sprint/a11/$test.py" || exit 1
done
```

All checks require assertions enabled. The scripts use SymPy, pplpy and NumPy. The finite polytope tests are rational. The [rigidity check](rigid.py) uses a floating-point proposal and integer verification, so its reported positive margins can depend on the proposal. Each checker has recorded output in its same-name log. The analytic proofs use the [root cell calculation](../../geometry/root-cells.md) and explicitly linked graph and orientation lemmas.

These results leave the unrestricted packing problems open.
