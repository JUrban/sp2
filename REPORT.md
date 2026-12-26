# Sphere packing in open dimensions

**26 December update.** The [second report](sprint/REPORT.md) improves all 4,090 upper bounds in the first table. See the [extended table](sprint/results.csv), [proofs for higher dimensions](sprint/rates.md) and [new verification guide](sprint/REPRODUCE.md). The material below records the earlier sprint.

**Research checkpoint, 25 December 2026.** We obtained upper bounds for arbitrary packings and exact answers for several restricted families. The unrestricted maximum density remains undetermined in every previously open dimension considered here. The proofs and verification code are ready for independent review.

## Upper bounds for arbitrary packings

The [main table](results.csv) gives **4,090 strict upper bounds** on the fraction of space occupied by congruent balls. It covers dimensions 5 through 4,096 except 8 and 24. An [explicit formula](weighted/tail.md) applies in every dimension from 4,096 onward. In the first 90 rows the comparator is [Kravatskiy's supplied table](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82). The largest relative gain there is about 0.16904% in dimension 43. The new ceilings in dimensions 5, 6 and 7 are respectively **0.504437297706625**, **0.400339769586546** and **0.316363789524426**.

![Relative decrease in the occupied-density upper bound](notes/comparisons.png)

For $n\ge97$ the comparator is the [unweighted spherical projection bound](weighted/README.md) at a specified Jacobi degree. The logarithmic weight alone gives less than 32.3% of that bound in all 4,000 tested dimensions. From 4,096 onward the uniform theorem gives less than 27.8% for every integer degree from $0.05n$ to $0.07n$. The asymptotic argument gives a factor $2/e^2+o(1)$. This is a constant-factor result for a classical method. Other [asymptotic results](https://openai.com/index/ten-advances-in-mathematics/) give stronger exponents. The comparisons do not establish worldwide priority.

<!-- page -->

## What the geometry proves

**A seven-dimensional obstruction.** A unit-ball packing can have a central Voronoi cell of volume $232/15<16$ even with all 126 standard $E_7$ contacts. This contradicts the pointwise claim in the [abstract of a 7D preprint](https://www.preprints.org/manuscript/202606.1534). The example extends to saturated periodic packings. It does not settle the average cell volume. The [sharp minima](geometry/root-cells.md) under full standard contacts are $89/90$, $59/60$ and $29/30$ of the lattice cell volumes in dimensions 5, 6 and 7.

**Rigidity from partial information.** At separation $\sqrt2$, take any nonempty subset of centers. Suppose each center in it sees, within that same subset, at least 38 of the 40 directions of $D_5$, 68 of the 72 of $E_6$, or 121 of the 126 of $E_7$ at contact, according to dimension. Orientations may vary. The [incomplete-star theorem](geometry/incomplete.md) puts the entire packing on the corresponding lattice. The sharp density bound persists under a uniform positive tolerance, whose value is unknown.

A different [sharp criterion](geometry/crystallization.md) starts with two touching centers that have full standard contacts. Call the other centers lacking a full configuration defects. If each defect touches at most 16, 28 or 46 defects respectively, the whole packing lies on the lattice. Under saturation it equals that lattice. Raising any threshold by one allows a saturated periodic counterexample.

**Layers and constructions.** The [proof index](README.md) includes sharp theorems for independently oriented layers in dimensions 5–7 and 9–13. A separate [10D argument](geometry/planar10/README.md) excludes full $D_8$ layers over a plane from attaining a known packing density. In 26D, [Kummer's eight-site packing](constructions/kummer26/README.md) is strictly locally optimal up to isometry for each fixed finite-index supercell. Its neighborhood may depend on the supercell. We found no unrestricted lower record.

## Verification and research priorities

The [initial sweep](notes/first-sweep.csv) checked 273 endpoints. For dimensions 9–279 the logs record 7,414,615 triangle regions and 27,546 pair intervals. The [weighted calculation](weighted/README.md) added 4,000 endpoints, improving 58 of the 183 overlapping entries. The table retains the better bound in each dimension. [Reproduction instructions](REPRODUCE.md) list the external inputs. We replayed the cited low-dimensional numerical packages for 5–7 and relied on a published average count in 9D. We used no proof assistant.

**Next priorities.** In 5–7D, a global proof needs to control packings with large regions lacking the prescribed neighborhoods. The counterexample rules out a pointwise lattice-volume route. In 9D the two-neighbor condition for planar $D_7$ layers remains a specific obstacle. In higher dimensions, the next numerical test is to optimize the angular parameter between Jacobi endpoints and retain a uniform sign certificate. The [initial plan](notes/plan.md) and [weighted strategy](weighted/PLAN.md) record the changes of direction.
