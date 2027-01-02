# Congruent ball packings

For **arbitrary packings** in dimension 16, the [verified upper bound](followup/general16/tapered/README.md) is **0.022327639050894**. The target is $\pi^8/(16\cdot8!)=0.01470816439743\ldots$. The general problem remains open. See the [replay instructions](followup/general16/tapered/README.md#reproduction) and [seven-page proof](followup/general16/tapered/tapered.pdf). It is the strongest unrestricted bound located in a [January 2 comparison](followup/general16/READER10.md), pending independent review.

For packings on or [close to the reciprocal Barnes–Wall grid](followup/general16/sparsegrid/marked/README.md), the bound is **1.029653 times Barnes–Wall** with arbitrary occupancy. The [obstruction through six points](followup/general16/uniqueness/torus/README.md) and [stronger four-point tests](followup/general16/uniqueness/torus/mixture/swap/README.md) concern proof methods for the general problem.

**[A sharp bound allowing thirds](followup/general16/repeated/three/ternary.pdf)** · [Companion proof](followup/general16/repeated/three/thirds.pdf) · [Guide and checks](followup/general16/repeated/three/README.md). In dimension sixteen take squared distances $s$ with $3s/2$ integral and always in $0,3,4,5$ modulo six, or always in $0,3,1,2$. A single fractional squared distance forces a density gap of at least $1/4096$ relative to Barnes–Wall.

**[The sharp bound with integral squared distances and a single odd residue](followup/general16/repeated/odd/integer/integer.pdf)** · [Proof guide and checks](followup/general16/repeated/odd/integer/README.md). In dimension sixteen, allow all integer squared distances provided the odd ones are congruent to each other modulo four. No assumption on binary rank, determinant or periodicity. The bound includes a quantitative cost for each site involved in an odd pair.

**[December 30 report on dimension sixteen](followup/general16/DAY2.pdf)** · [Results and reproduction](followup/general16/DAY2.md) · [What density forces on neighbors and triangles](followup/general16/response/README.md)

**[One-page map of the 16D packing problem](followup/general16/map.pdf)** · **[Earlier guide to the 16-dimensional results](followup/solo16/highlights.pdf)** · [Lattice results and earlier work](followup/solo16/README.md) · [General packings](followup/general16/README.md) · [Notebook](followup/general16/NOTEBOOK.md) · [Open questions](followup/general16/QUESTIONS.md)

**[Lattice packing in dimension sixteen](followup/solo16/single/single.pdf)** · [Standard Python checker and instructions](followup/solo16/single/README.md) · [Earlier 19-page version](followup/solo16/lattice/lattice.pdf). The 14-page research draft gives a computer-assisted argument that the Barnes–Wall lattice is the unique optimal packing lattice in dimension 16 up to similarity. The mathematics and software await independent review.

**[Packing rounded copies of the Barnes–Wall Voronoi cell](followup/general16/replace/tiles/tiles.pdf)** · [Conditions and review notes](followup/general16/replace/tiles/README.md). The sharp density holds for all congruent copies, with a fixed positive amount of rounding. This leaves the sphere case open.

**[Arbitrary subsets of integral lattices](followup/general16/defect/color/color.pdf)** · [Conditions and review notes](followup/general16/defect/color/README.md). The analytic upper bound is sharp for arbitrary occupancy on any lattice with integral inner products at separation two. It also permits colors or unit-vector marks chosen locally.

**[Kissing number at most 6999 in dimension sixteen](followup/general16/angular/record/kiss.pdf)** · [Input and two exact replays](followup/general16/angular/record/README.md). This bound applies to all kissing configurations. The proof builds on Alexey Kravatskiy's method and uses a sharper allowance for points near a bisector together with 195 additional projection terms. For [neighbors at mixed distances](followup/general16/mean280/taper/total/README.md) the new weighted bounds extend through squared distance 4.2.

**[Obstructions through six points](followup/general16/uniqueness/torus/holes.pdf)** · [Check, proof guide and scope](followup/general16/uniqueness/torus/README.md). Cohn, de Laat and Salmon, Definition 2.2, gives at least **1.601806** times Barnes–Wall at three points, **1.201354** through five and **1.001129** through six. Even the last example survives certain [endpoint squares](followup/general16/uniqueness/torus/axes/tenth/README.md) or [midpoint squares](followup/general16/uniqueness/torus/axes/halfway/README.md). An unrestricted square of a quadratic count can detect it already at four. These are formal moment examples. For a different example see [the earlier continuous construction](followup/general16/uniqueness/cyclic/README.md).

**[One missing neighbor in dimension sixteen](followup/general16/round/missing/missing.pdf)** · [Hypotheses and checks](followup/general16/round/missing/README.md). If a nonempty subset has 4319 contacts per site within it with integral products, all additional admissible sites fit simultaneously. Filling them gives the unique maximal extension, periodic with 4320 contacts at every site and number density $1/16$. For sufficiently small positive errors the entire packing still obeys the sharp upper bound.

**[Short labels in dimension sixteen](followup/general16/reflectcode/sumfree/counting/README.md)** · [New seven-page draft](followup/general16/reflectcode/sumfree/counting/counting.pdf) · [A common stretch](followup/general16/reflectcode/singleline/fifteen.pdf). For binary packings the sharp bound holds above 793/2048 occupancy at every rank or above one quarter when the short labels have rank at most nine in the full parity quotient. See also the [sharp grid result for all 34 partitions into four blocks](followup/general16/blocks/mixed/README.md).

**Selected extensions beyond lattices** include [independent displacements near linear images](followup/general16/stretch/stretch.pdf), [the 13-direction theorem](followup/general16/reflectcode/layers/layers.pdf), [sharp bounds for pieces in different orientations](followup/general16/localcell/pieces/pieces.pdf) and [nonintegral minimizing metrics for fixed codes](followup/general16/reflectcode/perfect/perfect.pdf). The [general guide](followup/general16/README.md) lists hypotheses and verification instructions.

**[16D follow-up](followup/d16/README.md)** · [Two-page PDF](followup/d16/note.pdf) · The review of the Opus certificate and the subsequent refit give a strict upper bound of **0.022860998147921**. The sprint reports and tables below preserve the earlier results.

**[Reports and data](deliverables/README.md)** · [Public comparison in 90 dimensions](deliverables/comparison/README.md) · [Final PDF](deliverables/sprint-final/sphere-packing-report.pdf) · [All 65,530 tabulated bounds](deliverables/sprint-final/results.csv)

**26 December update.** The [second report](sprint/REPORT.md) improves all 4,090 upper bounds in the first table. See the [extended table](sprint/results.csv), [proofs for higher dimensions](sprint/rates.md) and [new verification guide](sprint/REPRODUCE.md). The material below records the earlier sprint.

Research log and proofs, started 25 December 2026. **No previously open unrestricted dimension has been solved here.** The main results are strict upper bounds for arbitrary packings, exact theorems under structural hypotheses, and a local counterexample. These are working proofs and computational certificates subject to independent review.

## Upper bounds for arbitrary packings

[Research report](REPORT.md) · [Density endpoints and witnesses](results.csv) · [Verification guide](REPRODUCE.md) · [Initial triage](notes/plan.md)

The table contains **4,090 strict upper bounds** for the occupied volume fraction in dimensions 5 through 4,096, excluding the solved dimensions 8 and 24. A [uniform theorem](weighted/tail.md) covers every higher dimension. The first 90 rows improve the corresponding entries of the [pinned SpherePackings snapshot](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82). Starting at dimension 97 the table compares with the unweighted Jacobi endpoint bound at the specified degree. The [first sweep](notes/first-sweep.csv) retains the separate [Cohn–Zhao Appendix A](https://arxiv.org/abs/1212.5966) comparisons. A comparison with one snapshot or one formula does not establish priority. A smaller upper bound does not produce a packing of that density.

| Dimensions | Method and proof |
|---|---|
| 5, 6 | [Joint convexity of the flag integral](flags/README.md) and [two-face redistribution](flags/feedback.md). The external cropped-volume certificates also passed fresh checks. |
| 7 | [Positive truncation, rational interpolation and direct exterior integration](flags/direct7.md). The external numerical certificates passed both [Python checks](flags/external/7/replay.log). |
| 9–23, 25–48 | [Free relative amplitude and extra neighbor counts](bounds/README.md). The nine-dimensional average neighbor theorem is an external input. |
| 49–96 | [Refitted cyclic kernels and a separate origin optimization in 51D](high/README.md). |
| 97–128 | [Rational angular and radial fits](beyond/README.md). The [bootstrap estimates](beyond/BOUNDS.md) are additional numerical comparisons. |
| 129–279 | [Extensions of the compact kernel method](far/README.md) with a [separate dimension inventory](far/BOUNDS.md). |
| 97–4,096 | [Logarithmic radial averaging](weighted/README.md). Of the 183 dimensions overlapping the two previous rows, 58 improve. |
| 4,096 and above | [Uniform factor below 0.278](weighted/tail.md) for all degrees in a stated range. |

The higher-dimensional comparison column is rounded outward. The parts-per-million decrease uses the printed numbers. The [weighted verifier](weighted/verify.py) separately checks strict ratio bounds against the exact comparison formula. Import very small endpoints as strings or arbitrary-precision decimals to avoid underflow.

## Sharp geometry

* [Incomplete root configurations](geometry/incomplete.md). A nonempty subset with 38 of 40, 68 of 72 or 121 of 126 standard neighbors in the subset already forces containment of the whole packing. The density conclusion is stable under small errors.

* [Stability for approximate root configurations](geometry/stability.md). The same density ceiling survives small local perturbations, uniformly over all periods and without requiring exact contacts. The tolerance is existential.
* [Crystallization in 5D, 6D and 7D](geometry/crystallization.md). One touching pair with complete root configurations forces lattice containment when every other site lacking its root configuration touches at most 16, 28 or 46 such sites respectively. These thresholds are sharp even under saturation and periodicity. The corresponding sharp limits starting from one regular site are 11, 19 and 31.
* [A 128-center counterexample by hand](geometry/simple7.md). This elementary proof of a seven-dimensional unit-ball cell smaller than 16 uses no computation.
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
