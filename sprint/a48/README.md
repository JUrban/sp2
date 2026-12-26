# Audit of partial star theorems

**New density theorem.** [The sharp upper number densities hold with no prescribed good seed](density.md) if bad sites have at most 19, 36 or 61 other bad sites within distance 3/2 respectively. The proof combines [five-dimensional propagation](propagate.md) and [exceptional root graph estimates](exceptional.md) with [close-pair Fourier bounds](low.md). The explicit tolerances are [$10^{-85}$ in dimension five](tolerance5.md) and [$10^{-36}$ in dimensions six and seven](tolerance.md). [Periodic layer examples](layers.md) show that cap 19 is **optimal for the periodic equality and mean error conclusions**. Analogous failures occur at caps 40 and 72 in dimensions six and seven. See [the subsequent strengthening in those dimensions](../a47/stars/strong.md) for higher sufficient caps.

**New result.** [The regular triangle containment threshold in five dimensions is exactly 17](triangle.md). Degrees 18 and 19 already allow failure under periodicity and saturation. This complements the sharp thresholds 33 and 55 of [the triangle proof](../a11/triangle.md).

**Incomplete subsets.** [At least 37 of the 40 prescribed neighbors in a nonempty subset suffice at tolerance $10^{-80}$](cross.md) in dimension five. The three omissions may be arbitrary. A separate [explicit argument for the general omission theorem](arbitrary.md) allows 36, 66 or 118 prescribed neighbors in dimensions five, six and seven respectively at tolerance $10^{-3000}$. The explicit defect bounds above are independent of this last argument.

**Five arbitrary omissions.** At zero tolerance in dimension five, [35 prescribed contacts force the entire selected subset into a unique lattice](align5.md). Five omissions already admit a periodic example with **no** injective assignment of all sites to nearest lattice positions. Thus four is optimal for the nearest assignment method. [Sharp density and periodic uniqueness follow at 35 neighbors](outside.md) if every remaining site has at least 17 contacts in the selected subset, in particular if the subset is the whole packing. Both conclusions persist at some positive tolerance. The 17 is optimal for containment. The general density question with five omissions remains open.

## Scope

I reviewed the notes and code under [a11](../a11/README.md) at commit `081c89c`. I found no fatal issue. The following items distinguish a replay from additional independent checks.

* I reran all five scripts listed in a11's README with the repository virtual environment, one BLAS thread and assertions enabled. All five outputs agreed byte for byte with their logs. I reviewed the chamber, closure, matching, orientation and polytope arguments against their implementations. I did not independently implement a second polyhedral conversion library.
* I also wrote [a second graph checker](graph.py) for the regular triangle theorem using Cartesian roots and the Python standard library. The checker verifies the graph inputs, generates all roots under the given simple reflections, checks the spreading and comparison tests, and tests the motif for **every** second root adjacent to a fixed first one. It verifies an annihilating polynomial for the adjacency matrix on a coordinate vector, sufficient on the whole space by verified transitivity. Connectivity gives simplicity of the top eigenvalue. Only spectral inequalities are needed.
* For the boundary estimate, fix an unordered triple $F$ of regular contacts and a triple $Z$ outside their closed neighborhoods. Every point of $N[F]\cap N[Z]$ is in the external boundary of any admissible set $T$ of regular contacts satisfying $F\subseteq T$ and $N[T]\cap Z=\varnothing$. Join $N[F]\setminus(N[Z]\cup F)$ to $N[Z]\setminus(N[F]\cup Z)$ by vertex-disjoint paths with interiors outside both closed neighborhoods. Each path supplies an additional distinct boundary vertex by crossing from $T$ to its exterior, or by starting outside $T$. The checker validates the actual paths, including disjointness. It groups unordered $F$ containing a fixed vertex by reflections fixing that vertex, then tries every $Z$ without further symmetry reduction. The counts in [the log](graph.log) are 10,653, 66,101 and 500,214 tests. All give at least $18,34,56$ boundary vertices respectively.
* The optional [five-dimensional obstruction check](triangle.py) counts absolute coordinate types and contact degrees directly. The proof in [triangle.md](triangle.md) requires no machine verification.

See also [the separate review of our density argument](../a47/stars/README.md) through commit `1f476d0`.

## Analytic checks

**Triangle.** At a marked defect, a regular aligned neighbor forces every member of its closed neighborhood. Any regular site in that neighborhood is aligned by regular contact propagation. The boundary estimate therefore excludes three unforced labels. A regular site at any other present root label is also aligned by the comparison list, which loses at most two entries. Reflection generation after these deletions is checked independently. This justifies counting *all* newly forced regular sites as aligned when invoking the propagation rule. In dimensions five and six the additional regular source is indeed outside the original list when needed. In the five-dimensional shell of a marked defect the missing count $h$ is positive, which is essential to the strict inequality $17+h+2(4-h)<25$. At positive tolerance good labels can be lost when passing from actual regularity in a limit to the surviving labels. The proof uses the weaker label count of at least $N-2-B$ good neighbors at each surviving nongood label, valid since $\sqrt2<3/2$. This gives the required triangle by the eigenvalue and projection argument. Nonemptiness of the seed controls pointed limits via the distance-six intermediary. In the seven-dimensional sharpness argument equality forces all three extremal weights to belong to one Weyl orbit. Their nonzero differences have squared norm at least two, incompatible with $9/8$.

**Numerical estimates.** In [the volume bound](../a11/volume.md) the antisymmetric gauge rows vanish at a minimizing frame because $A^{-1}B$ is skew for the simple-root metric $A$. The moment matrix acts in simple-root coordinates and is conjugate to its symmetric Euclidean representative. The integer residual in the factorization certificate has a positive diagonal greater than each off-diagonal absolute row sum. The integer product bound $882(6\cdot10^7)^2+65\cdot10^{14}<2^{63}$ and residual entry bound $10^{13}$ also make accumulation of the absolute row sums safe. The least explicit missing-facet gain before perturbation is $7/(100\cdot64\cdot126)$, above $10^{-6}+70\cdot10^{-10}$. The losses per full-star error from the clean-site sum are at most $1.296\cdot10^{-6}$. The path, frame and label errors in [the explicit result](../a11/explicit.md) satisfy $10\sqrt7\cdot502<15000$, $110+15000\sqrt2\binom{110}2<2\cdot10^8$, and $60\cdot2\cdot10^8\cdot10^{-31}=1.2\cdot10^{-21}$. The defect conversion uses $2(1+200\cdot126\sqrt2)<10^5$, so its input tolerance $10^{-36}$ fits the preceding result.

**Additional omissions.** In [the extension](../a11/extension.md), an extra contact with fixed violation set uses a nonroot in the convex decomposition by strict convexity. The pairwise inequalities from the cut therefore exclude a second contact for that set. In five dimensions the surviving four comparison pairs either span the full system or give a common coordinate $D_4$. In the latter case one exterior contact in the other frame forces clique omissions leaving at least two reciprocal exterior contacts, violating the clique uniqueness bound. With none, all four specific exterior directions are omitted at both ends, and the intermediate shared step resolves the frames. The chamber enumeration and cut use weak inequalities in supersets of the actual admissible vectors, which is the safe direction. For the assignment argument the minimal Hall violation uses all choices of each violating site, including an exact nearest choice in the approximate graph. This is what permits the ten-choice bound. In the unused-position argument each fixed-depth cross path is determined by its endpoint even if cycles exist. The cluster polynomial sums have a positive net coefficient of the first moment after using the cubic estimate. In particular for dimension seven it is $4/9-4/27>0$. At tolerance tending to zero, assignment displacements are bounded, so unassigned positions persist under local limits after extraction. The movement loss per missing root site is at most $10^7\cdot3\cdot10^{-32}\cdot10^{14}=3\cdot10^{-11}$. The last coefficient $10^{-26}$ of [the average bound](../a11/average.md) requires at most $2\cdot10^{-7}$ per missing root site. Both fit within $5\cdot10^{-7}$.

## Reproduction

Run from the project root, with assertions enabled.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.
venv/bin/python sprint/a48/triangle.py
venv/bin/python sprint/a48/low.py
venv/bin/python sprint/a48/cross.py
venv/bin/python sprint/a48/propagate.py
venv/bin/python sprint/a48/exceptional.py
venv/bin/python sprint/a48/sources.py
venv/bin/python sprint/a48/align5.py
venv/bin/python sprint/a48/nearest5.py
venv/bin/python sprint/a48/margins.py
venv/bin/python sprint/a48/graph.py
for check in sharp gaps rigid extension triangle
do
    venv/bin/python "sprint/a11/$check.py" || exit 1
done
```

The integer margins printed by a11/rigid.py may vary across Cholesky implementations. This is a paper-and-code audit, with no formal proof assistant involved.
