# First triage, 25 December 2026

The target is the maximum upper density of congruent balls in Euclidean space, with no restriction to a lattice or a particular period. The supplied snapshot of [Henry Cohn’s tables](https://dspace.mit.edu/handle/1721.1/153311) gives exact values in 1–4, 8 and 24. Use it as a working classification, subject to review of recent proofs.

Our principal numeric benchmark is [Alexey Kravatskiy's SpherePackings](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82), available in external/alexlegeartis_SpherePackings at that commit. In its research directory use contact_layers_20261225 and vertex_transfer_20261225 through dimension 48 and two_shells_20261225 for higher dimensions. For a strict improvement, compare to that dimension's strongest supplied bound, even where an earlier table lists a weaker one. An improvement relative to a snapshot does not establish priority.

## Work in parallel

| Track | Initial test | Evidence needed to promote |
|---|---|---|
| Local geometry | Identify which 4D steps extend to 5–7. Try sharp special classes if the global inequality fails. | Proof with equality cases or a concrete obstruction |
| Constructions | Examine Kummer’s new 26D example, adjacent layers and perturbations. | All-distance check and exact center density |
| Bounds 9–48 | Free the relative amplitude of the nonorigin features, then optimize shape. | Certified signs for every triangle, pair, frequency and outer ray |
| Bounds 49–96 | Generalize low-dimensional angular or radial advances. | Same checks and local comparisons |
| Bounds 5–7 | Strengthen vertex transfers by convexity and geometry. | Exact rationals and written proof with explicit dependencies |

The current runtime has room for three concurrent Sol workers plus the lead. CPU allocations are 0–3, 4–7, 8–11 and 12–19. No formal proof software is needed. A failing LP or unsuccessful search is not an impossibility proof. Save failed approaches when they establish a real limitation.

## First mathematical idea

In the two-shell construction keep the origin vector fixed and multiply every nonzero vector feature by a common positive number t. This multiplies every cyclic triangle sum by t squared. The pair allowance changes from h(2a-bh) to th(2a-bth) up to a common factor. For t just above 1 the loss at contact is quadratic, but away from contact the rise can be first order. This can be tested independently of angular discovery.
