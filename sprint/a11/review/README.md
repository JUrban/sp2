# Audit of contact alignment and degree bounds

I reviewed [a48](../../a48/README.md) through commit `022cc72`, [a47's strong degree result](../../a47/stars/strong.md) at `3f99c90`, and the [degree-71](../../a47/stars/seven.md) and [eleven-contact](../../a47/stars/eleven.md) additions through `07e033f`. I found no blocking defect. The proof checks below use exact arithmetic for the finite claims. The mathematical deductions and their interfaces were reviewed by hand.

## New results

[The good-neighbor alternative](alternative.md) sharpens the degree results. With the given bad-degree caps and tolerances, a bad site cannot have an intermediate number of good neighbors. The same side of each gap applies throughout a packing, except that in dimension five a site with zero good neighbors can also occur in the high case. All six endpoints occur in periodic examples.

| System | Bad-degree cap | Tolerance | Low case | High case |
|---|---:|---:|---:|---:|
| $D_5$ | 19 | $10^{-85}$ | $0$ to $3$ | $0$ or at least $18$ |
| $E_6$ | 39 | $10^{-36}$ | $0$ to $4$ | at least $29$ |
| $E_7$ | 71 | $10^{-36}$ | $0$ to $6$ | at least $49$ |

[The alternative degree-71 proof](cap71.md) uses triple faces and the exclusion of $K_{2,3}$ in a graph of singleton overlaps to show that seven good neighbors already force at least 49 in dimension seven.

[The 35/17 theorem](quantitative.md) gives an explicit common tolerance $10^{-2400}$ in dimension five. With 35 prescribed $D_5$ neighbors in a nonempty selected subset, its sites have radius-100 charts to error below $10^{-65}$. With a further 17 nearby selected neighbors per outside site, the whole packing has the sharp density bound, periodic uniqueness and average star-error coefficient $10^{-7}$. This includes the case where the selected subset is the whole packing.

The extra condition is essential for the **containment** claim at zero error. The density question at 35 with arbitrary additional sites remains open. Five omissions already obstruct assignment to nearest positions, even periodically. The exact counterexamples, including the 17-contact threshold, are checked below.

## Independent finite checks

| Code and output | Checks |
|---|---|
| [contacts.py](contacts.py) · [log](contacts.log) | Sort signed coordinates, enumerate ten upward closed sets and intersect rational bounding hyperplanes by integer elimination. Unfold the cut lists without a stabilizer reduction. The 480 compatible triples each use all five omissions, have no common neighbor of those omissions and permit no fourth candidate. The same calculation certifies the strict numerical margins used in the new proof. |
| [frames.py](frames.py) · [log](frames.log) | Close labels under negation and root differences. Exclude reflected four-cliques by a matching or by fixing the column omissions. Exhaust all 658,008 five-sets by generating those containing each obstructing triple. Independently count the two deletion examples by scanning integer boxes around them. |
| [faces.py](faces.py) · [log](faces.log) | Generate $E_6,E_7$ from the simple-root Gram matrices. Rebuild the overlap problems with a different bounding box in simple-root pairing coordinates. Verify the singleton, pair and triple limits, including the singleton support intersections used for the sharp alternatives. |
| [fastcuts.py](fastcuts.py) · [log](fastcuts.log) | Check all four exceptional-system caps by the greedy ordering and repeated pruning in [the final proof](cap71.md), with smaller-side minima five, five, six and seven at caps 39, 64, 69 and 71. |
| [cuts.py](cuts.py) · [log](cuts.log) | Recompute four-label neighborhood restrictions and the graph separator checks for degrees 39 and 64. Use direct disjoint edges when possible and an integral maximum flow through split vertices otherwise. |
| [incidence.py](incidence.py) · [log](incidence.log) | Generate the 945 profiles of $E_6$ by Gray code on the rows. Reproduce the 190, 21 and zero surviving parameter counts and the minima of $k$. For $E_7$ check a cubic annihilating polynomial on the centered product matrix and exclude all 1,220 cases using integer squared gaps. |
| [shape.py](shape.py) · [log](shape.log) | Check the allowed six-omission chamber and vacancy estimates by solving active hyperplanes. Test all 560 losses of three whole pairs in the reflection argument. |
| [seven.py](seven.py) · [log](seven.log) | Verify the intermediate cap 69 and provide the greedy cut and small-set routines for the final cap. |
| [cap71.py](cap71.py) · [log](cap71.log) | Recompute the final 71 bound with a smaller witness threshold, different tight-face argument, two-sided incidence pruning, and all 30,511 shell tests. |
| [endpoints.py](endpoints.py) · [log](endpoints.log) | Verify the two endpoint constructions in each dimension and list their full bad-degree histograms. |
| [bounds.py](bounds.py) · [log](bounds.log) | Check scalar inequalities for the alignment and admission estimates, chart overlap, cluster polynomials, mixed degrees and summed errors by rational arithmetic. |

### Why the alternative face calculation suffices

For a physical vector $y$ use $x_i=4\langle y,\alpha_i\rangle$ in the basis of simple roots with Gram matrix $G$. Then a root of simple coefficients $c$ pairs with the doubled physical vector in doubled root coordinates to $c\cdot x$. Products between two doubled points are $x^\top G^{-1}x'/4$. The new box $|x_i|\le9$ contains all the rescaled points used for the overlap proof since $4\sqrt2(\sqrt2+10^{-36})<9$. For connected triples choose a member adjacent to both others and move that member to the first simple root. Stabilizing reflections suffice to enumerate the remaining choices. They are transitive on its adjacent labels in both graphs.

This check uses the same exact PPL conversion library as the original calculation. All vertex denominators are at most nine in the new coordinates. For the near-equality argument the diameter of the new box in doubled physical coordinates is below 150. Indeed its square is bounded by $81\sum_{ij}|(G^{-1})_{ij}|$, and that sum is 78 or $399/2$ respectively. Hence $150\cdot2\cdot10^{-23}+10^5\cdot10^{-36}<10^{-20}$. Thus the tight face limits also apply to sufficiently accurate contacts with the stated tolerance.

### Why the separator check suffices

For a putative cut of size at most $B$, take the two disjoint sides $T$ and $R\setminus N[T]$, each of size at least five. Each contains a triple of external boundary larger than $B$, a quadruple of that type with every triple small, or a quintuple with every triple and quadruple small. The witness enumeration may retain additional quintuples. Any first witness can be moved to contain the first simple root. The remaining reductions use only reflections preserving the fixed labels. For witnesses $F,H$ on opposite sides, put $W=N[F]$, $V=N[H]$. All members of $W\cap V$ lie in the cut. In the rest of the graph use disjoint paths from $W\setminus(V\cup F)$ to $V\setminus(W\cup H)$ with interiors outside $W\cup V$. Every path requires a separate cut vertex, possibly an endpoint. Splitting each vertex into an input and output joined by a capacity-one edge enforces disjointness. The checker verifies a total cut requirement of at least $B+1$ for each witness pair.

## Hand review and direct replays

* [Five omissions](../../a48/align5.md) and [outside sites](../../a48/outside.md). The common hyperplane case uses a signed half-coordinate basis in one of the two systems. Distinct exterior contacts force at least six omissions, so a disagreement can occur in at most three directions per site. The intermediate comparison works at both ends. The vacancy count uses the 11-neighbor bound from an adjacent pair. The parity proof after translation treats both parities, including the tetrahedron and complementary-pair cases. The new proof above also treats approximate comparisons without requiring that a shared site be selected in both directions.
* [Arbitrary omissions](../../a48/arbitrary.md). The two scales separate the reverse-step matching error from the second comparison radius. The full-polytope cuts are invariant under changes of representative. The nonroot weights give a strict pairing gap larger than the perturbation budget in all three pairs of cases. The lattice chart integration tests hold even using $\pi>3.14$. The link and actual nearest scales allow all cross alternatives to be linked. In a finite minimal Hall violation every linked position is shared, so the count of choices rules it out. At a cluster one strict row gives more loss than all the possible positive off-diagonal terms. The alternative branching count $9^{20}$ exceeds the packing count in radius 52.
* [Three omissions](../../a48/cross.md) and [degree 19](../../a48/tolerance5.md). In the small triple case the supports fix the common signed coordinate labels in the convex combination. The improved frame estimate $10^8\eta$ is applied only at sources with at most two omissions or a small triple. The stronger reverse comparison in the general proof uses the augmented list only when the reverse is unselected. The shell closure adds an optional unmarked neighbor as a passive label. This prevents using an unproved frame estimate at a source. The nearest cross test has strict room for the error terms, including the secant estimate and the single negative Gram row.
* [Degrees 36 and 61](../../a48/tolerance.md), and [degrees 39 and 64](../../a47/stars/strong.md). The two reductions use different witness counts. In the stronger proof the 39 bound needs the improvement by eight in the ordered singleton overlap sum. The resulting 656 is strictly below $160^2/39$. Markedness is intrinsic, while absence is defined only inside the fixed chart. The four-omission cover recursion in six dimensions includes every feasible completion by retaining any three holes or an admissible four before further additions. Later tests can discard marked-source candidates only after proving the corresponding row constraints necessary for all actual sources. These eliminations run in the same fixed shell. The ten-step chart and its first-discovery drift leave room for every invocation. In seven dimensions the four-omission and four-good contradictions precede the spectral test. The mixed bounds $1517/31$ and $3724/41$ are within the Fourier certificate.
* [Degree 71](../../a47/stars/seven.md). The count over random edges is justified conditionally on a fixed first edge. Two edges attaining overlap 27 in the same other three-member component would share a site with a unique possible partner. The second-shell recursion distinguishes budgets at a proposed full set from the larger budget still available to supersets. The two terminal spectral cases use the same incidence matrix under reflection. The strengthened chart drift bound holds at $41^7$ steps. The [alternative proof](cap71.md) uses 56, 7,958 and 125 secondary searches in the first three direct tests. Their counts differ from the original because the partial row tests and search order differ. All five surviving branches at size five are excluded by testing possible directions again at fixed omissions.
* [Eleven contacts](../../a47/stars/eleven.md). The vacant cross argument excludes all but the signed triples, and any sign loss exceeds the tolerance if the third coordinate exceeds $\nu$. The complementary case leaves at most six labels. The threshold is sharp by the signed positive triples at the off-lattice insertion.
* The [layer constructions](../../a48/layers.md) force different periodic maximizers at bad degrees 20, 40 and 72. The degree-19, degree-39 and degree-71 caps are therefore sharp for periodic uniqueness and the positive mean-error conclusion. The density inequalities at the next degrees remain separate questions. The [triangle deletion](../../a48/triangle.md) closes the earlier exact containment question in dimension five at degree 17.

I replayed the a48 checkers and the full a47 numerical checkers listed below. The cover and source-elimination routines in `strong.py` were reviewed and replayed directly. The independent reimplementations cover the faces, cut tests, scalar estimates, incidence profiles and final degree-71 propagation. These are computational checks paired with mathematical proofs, without a proof-assistant verification.

## Replay

From the repository root with assertions enabled, using the repository Python environment with SymPy and pplpy installed, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.
taskset -c 19 bash sprint/a11/review/replay.sh
~~~

The default uses the faster greedy check. Set `FULL_FLOW=1` to include the slower independent matching and maximum-flow computation, which requires NetworkX. Use another available core in place of 19 when needed.
