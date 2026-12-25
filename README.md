# Congruent ball packings

Research log and proofs, started 25 December 2026. **No previously open unrestricted dimension has been solved here.** The main results are strict upper bounds for arbitrary packings, exact theorems under structural hypotheses, and a local counterexample. These are working proofs and computational certificates subject to independent review.

## Upper bounds for arbitrary packings

[All endpoints, comparators and witnesses](results.csv) · [Verification guide](REPRODUCE.md) · [Initial triage](notes/plan.md)

The table contains **273 strict upper bounds** for the occupied volume fraction in dimensions 5 through 279, excluding the solved dimensions 8 and 24. The first 90 rows, covering all open dimensions from 5 through 96 in the supplied classification, improve the corresponding entries of the [pinned SpherePackings snapshot](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82). The rows from 97 onward compare with the finite-dimensional [Cohn–Zhao bound](https://arxiv.org/abs/1212.5966) because the supplied table ends at dimension 96. A comparison with one snapshot or one bound does not establish priority. A smaller upper bound does not produce a packing of that density.

| Dimensions | Method and proof |
|---|---|
| 5, 6 | [Joint convexity of the flag integral](flags/README.md) and [two-face redistribution](flags/feedback.md). The external cropped-volume certificates also passed fresh checks. |
| 7 | [Positive truncation, rational interpolation and direct exterior integration](flags/direct7.md). The external numerical certificates passed both [Python checks](flags/external/7/replay.log). |
| 9–23, 25–48 | [Free relative amplitude and extra neighbor counts](bounds/README.md). The nine-dimensional average neighbor theorem is an external input. |
| 49–96 | [Refitted cyclic kernels and a separate origin optimization in 51D](high/README.md). |
| 97–128 | [Rational angular and radial fits](beyond/README.md). The [bootstrap estimates](beyond/BOUNDS.md) are additional numerical comparisons. |
| 129–279 | [Extensions of the compact kernel method](far/README.md) with a [separate dimension inventory](far/BOUNDS.md). |

## Sharp geometry

* [Stability for approximate root configurations](geometry/stability.md). The same density ceiling survives small local perturbations, uniformly over all periods and without requiring exact contacts. The tolerance is existential.
* [Crystallization in 5D, 6D and 7D](geometry/crystallization.md). One touching pair with complete root configurations forces lattice containment when every other site lacking its root configuration touches at most 16, 28 or 46 such sites respectively. These thresholds are sharp for containment.
* [Smallest central cell with all standard contacts](geometry/root-cells.md). The minimum Voronoi volume is respectively 89/90, 59/60 and 29/30 of the standard lattice volume in dimensions 5, 6 and 7. The construction works in saturated periodic packings. It refutes the proposed pointwise lower bound of 16 for a seven-dimensional unit-ball cell. Global density concerns the average over cells.
* [How many regular neighbors force the lattice cell?](geometry/second-shell.md) Even without prescribing the central contacts the exact thresholds are 31 of 40, 58 of 72 and 106 of 126 contacts, respectively. All three are sharp even in saturated periodic packings. A [nonregular site](geometry/defect.md) has at most 27, 51 or 93 regular neighbors, also sharp.
* [A lattice extension theorem](geometry/planar-extension.md). Fix a rank n−2 period lattice with covering radius at most one at separation √2. Optimizing over all allowable shifts over the plane has a lattice maximizer. The proof also gives a quantitative result up to squared covering radius 3/2.
* [Independently rotated fibers](geometry/rotated-fibers.md). For three-dimensional Barlow, four-dimensional D4 or five-dimensional D5 fibers over a plane, the sharp density is the density of D5, E6 or E7, respectively. See [vacancies](local/fiber-vacancies.md), [Barlow equality](local/barlow-equality.md), [nearby shapes](local/d3-fiber-perturbations.md), and [direct triangle proofs](local/d5-d6-fiber-triangles.md).
* [Independently rotated checkerboard layers](geometry/rotated-layers.md). For D8 through D11 layers over a line, sharp number densities in dimensions 9–12 follow from a rounding estimate and the constraints shared by three frames. The cases [9D](geometry/rotated-d8.md) and [10D](geometry/rotated-d9.md) also have individual arguments.
* [D8 layers over a plane in 10D](geometry/planar10/README.md). Even with independent rotations and arbitrary shifts the number density is at most 5000/4003, strictly below the known 5/4. The proof uses a [stronger three-layer inequality](geometry/weak-triples.md).
* [The sharp nine-dimensional bound for arbitrary D8 shifts over a line](local/d8-line-fibers.md) also handles two fibers at a single projected site. For D7 layers over the plane see the [sharp two-neighbor criterion](geometry/planar9.md), [shift classes and neighborhoods](local/d7-four-shift-fibers.md), [contact rows](local/d7-contact-rows.md) and [an obstruction to a two-color reduction](local/d7-odd-bond-cycles.md).
* [Independently rotated D12 layers in dimension 13](geometry/line13/README.md). A trace inequality and a telescoping four-gap estimate prove the sharp bound. The [integer check](geometry/line13/check.py) uses the standard library only.
* [Unions of rotated lattices](geometry/unions.md). Exact counts for every D5 through D15, and sharp half-integer layer results through dimension 16. The [covering-radius argument](local/maximal-checkerboard-bundles.md) permits independent changes of orientation between maximal bundles. See [continuous perturbations](local/checkerboard-half-grid-perturbations.md) and [the arbitrary D13 layer bound and obstruction](local/d13-arbitrary-layers.md).

## Constructions and local optimality

* [Kummer's eight-site packing in 26 dimensions](constructions/kummer26/README.md). The algebraic witness is verified directly. The packing is a strict local optimum up to isometry for each fixed finite-index supercell, with movable periods and centers. The allowed neighborhood can depend on the index.
* [Punctured Vardy-type families in 26–28 dimensions](constructions/vardy27/EXTENSIONS.md). Six prescribed families have matching constructions and upper bounds. See also the [27D planar case](constructions/vardy27/README.md) and [28D variable affine stocks](constructions/vardy27/FULL_BANKS.md). These are restricted theorems.

The construction notes use **center density**, which is occupied density divided by unit ball volume. Several geometry notes use **number density** at separation √2. Multiply this last quantity by the volume of a ball of radius 1/√2 to obtain occupied density.
