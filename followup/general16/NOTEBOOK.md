# Dimension 16 research notebook

[Guide to results](README.md) · [Earlier proof index](../solo16/README.md) · [Earlier highlights](../solo16/highlights.pdf) · [Open questions and priorities](QUESTIONS.md)

This is the running record of the solo work from revision `5237a8e` onward on the local branch `research/solo16`. Dates and times are UTC. The entries summarize findings and decisions. Proofs, hypotheses, certificates and replay commands stay with the individual papers. These are research drafts awaiting independent review. An arithmetic check here is an internal check. A fit on sampled data is only a lead.

## The question that has to survive every reduction

Normalize separation to two. The desired upper bound on the number of centers per unit volume is $1/16$, or an occupied fraction
\[
  \Delta_*=\frac{\pi^8}{16\cdot8!}=0.01470816439743082\ldots .
\]
A bound for **all periodic packings**, independent of period and number of translates, suffices by repeating large cubes with separating gaps. An upper bound for lattices alone leaves a large gap in the argument. Non-lattice packings already occur at the proposed optimum. See [the full contact configurations](../solo16/stars/stars.pdf) for examples. In dimension sixteen a proof that forced every equality case to be a lattice would be wrong.

A stronger target, attractive because failures have finite witnesses, is
\[
   \left|\bigcup_{x\in A}B_{\sqrt3}(x)\right|\ \ge\ 16\#A
\]
for every finite separated set $A$. It would imply the density statement by containment in an enlarged ball. The converse has not been established. A failure at this radius would leave open a different radius or a density proof allowing boundary errors.

## Results inherited on December 27

| Scope | Read first | What is still missing |
|---|---|---|
| All lattices | [Single lattice proof](../solo16/single/single.pdf) | Addition and the classes modulo twice the lattice are used. Arbitrary periodic centers do not have these operations. |
| All periodic examples with 4320 integral contacts at every site | [Stars](../solo16/stars/README.md) | No proof forces this local geometry in a hypothetical denser packing. |
| Arbitrary centers under a distance condition | [Nearly opposite partners](../solo16/annulus/partners/README.md) | The sharp bound is available if squared distances below 11.86 are among 4, 6, 8, 10. Several weaker local tests also suffice. What forces such tests, or controls violations, is unknown. |
| Arbitrary centers without extra hypotheses | [Three-point criterion and stronger local terms](../solo16/universal/criterion.md) | Starting upper bound 0.022455192541221. A large numerical gap remains. |

## December 27, 2026

### 19:19–19:32 · Replacing an asymptotic density estimate by a finite one

The positive Fourier energy used in the starting bound also applies to a finite set. The missing ingredient was a second function $g$ of total mass one that is nonpositive beyond $\sqrt3$ and has $\widehat g^2\le\widehat f$. With the Gaussian scales matched, these become two polynomial signs. The square of the difference between the union indicator and a multiple of $\sum g(\cdot-x)$ gives a nonnegative remainder, useful if seeking stability.

**Outcome.** The [finite volume paper](volume/volume.pdf) and [checks](volume/README.md) give 10.4800094644878 per center at the precise covering radius. Tests of the sharp geometry in larger neighborhoods allow simultaneous weights of 16 for good sites and a smaller universal weight elsewhere. The weighted statement has to work on arbitrary subsets with marks retained to yield disjoint assignments. Key revisions `105130c`, `97206dd`, `da2c33c`.

### 19:41–20:11 · Two ways of retaining more geometry in Fourier bounds

For two translates, round the shift to a half-period. The resulting lattice has a parity label. Sharp height bounds above its hyperplane of shortest odd vectors survive the rounding. [Details](center/README.md). The best tested height correction near the small-displacement endpoint missed the objective. Retain the centering, but further fits need a new geometric constraint.

For arbitrary packings, place an extra measure at midpoints of short edges. There are useful separation conditions between a center and a midpoint and between two midpoints. A positive semidefinite two-by-two Fourier matrix can encode both. [Derivation](midpoint/criterion.md) and [nine numerical trials](midpoint/README.md). The fitted scalar midpoint terms lost most of their apparent value once new continuous-domain violations were cut off. The directional data of the edge were discarded. A future test should retain them. Revisions `787bd77`, `97299f2`, `50671be`, `d78995b`, `0003761`.

### 20:08–20:09 · A small but reusable improvement

In the criterion the positive share charged to a long edge requires $r+s<2+e$ in normalized squared distances. Thus that charge needs comparison with the old radial function only up to $4+2e$. Beyond this point a sign suffices. This permits an inexpensive linear optimization of just the radial polynomial against any verified local witness. [Proof and replay](radial/README.md). First results were 0.022455112759 unrestricted and 10.4800422696859 finite. Revisions `99db9a5`, `2ef2000`.

### 20:16–20:49 · What can be carried over from dimensions 3, 4, 8 and 24?

* In [dimension 3](https://arxiv.org/abs/1501.02155) configurations of a whole neighborhood enter the proof. A local deficit can depend on cells that are forced to sit together.
* Two dimension-four manuscripts by [Li](https://hexagonmath.org/pdf/2612.02146v1) and [Jaswal](https://manvirjaswal.github.io/papers/sphere-packing-dimension-4/) motivate coupling cell-volume inequalities with neighbor counts. They are research references here. No result in this notebook assumes their correctness.
* The sharp pair Fourier bounds in [dimension 8](https://annals.math.princeton.edu/2017/185-3/p07) and [dimension 24](https://annals.math.princeton.edu/2017/185-3/p08) treat arbitrary periodic unions. In dimension 16 [Cohn and Triantafillou, Theorem 1.1](https://arxiv.org/abs/1909.04772) put the ordinary linear programming bound above $1.7\Delta_*$. Any Fourier attack needs additional geometry.

The direct simplex approach gave a useful negative result. At equality every admissible triangulation of an optimal example would force all its simplex inequalities to be exact. A subset absent in just one triangulation must have zero cost if all omitted costs are nonnegative. First, two differently scaled cross polytopes and a prism contradicted vertex and edge corrections and many higher face corrections. [First proof](cells/cells.pdf), revisions `7a19953`, `d10f72c`.

The stronger example came from looking at the 512 nearest sites on one empty sphere in a non-lattice packing. Three inscribed simplices use only a vertex coefficient and a single edge coefficient after the omission argument, even when weights are allowed on faces of **every dimension**. Their normalized vertex and edge angle totals would have to be collinear. One slope is below 0.127 and another exceeds 0.130. Two rational moment calculations agree. There is also an explicit small positive gap for this proof strategy. [Stronger proof](starcell/starcell.pdf), [checks](starcell/README.md), revisions `931279f`, `46c9db4`.

**Decision.** Stop trying to prove a sharp bound using a separate score on every simplex with a uniform vertex coefficient, congruence-invariant face coefficients and an all-subsets counting inequality as in that paper. Transfers between cells, selected incidences and proofs independent of a triangulation remain possible.

### 20:43–20:55 · Quadratic taper

A lighter taper on the projected three-neighbor term, followed by refitting the other coefficients, gives a checked bound of 0.022454809151424. Applying the radial comparison to this new base yields **0.022454729624861** and a finite weight of **10.4802196010269**. The unrestricted number is still about $1.527\Delta_*$. No reasonable extrapolation from such small improvements proves sharpness. [Inputs and arithmetic checks](taper/README.md), revisions `f72bfc1`, `600bce0`, `c5952a4`.

### 20:55–21:04 · A way to let nearby cells compensate each other

The [stress plan](strain/plan.md) replaces isolated simplex estimates by an integrated comparison on whole neighborhoods. Use squared contact-length excess $b_x$ summed over the original 4320 directions. The mean contact stress in each full reference packing is the identity after scaling. A periodic Poisson inverse writes its difference from the identity as two derivatives. Alternation cancels the third derivatives of the deformation, leaving quadratic interior errors. Neighboring reference charts need to agree on overlaps. They can have different physical orientations.

**Outcome.** The [new local volume proof](strain/strain.pdf) gives at least $16+b_x/135-Cb_x^2$ inside radius $\sqrt3$ to each site matching a reference through radius seven with sufficiently small perturbations. Uniform scaling shows the linear coefficient is best possible. Unit balls of the other sites are retained. The unresolved constants include the allowed perturbation. The main dependencies are the [contact star paper](../solo16/stars/stars.pdf), especially infinitesimal jamming and the polyhedral partition, and the proof of determination from the radius-$\sqrt8$ neighborhood. Revisions `879537d`, `470b8ee`.

### 21:07 · Current gap and test in progress

The best finite weight above leaves a deficit of about 5.52 per arbitrary site. The stress argument gives a surplus only near recognized configurations. A crucial missing argument would show that an unrecognized site either has enough volume itself, is supported by nearby surplus, or is incompatible with a sufficiently dense configuration.

A new numerical proposal changes the share width and the number of radial coordinates. The extra radial comparison has passed its polynomial tests. The base local checks are still running. In the independent checker an unused coefficient row exceeded its integer range, and for small width an expression for a constant derivative formed the square of a large reciprocal. The proposed changes remove the unused row and multiply by the interval reciprocal of the constant. The input inequalities are unchanged. Hold the density claim until the checks finish.
### 21:08–21:26 · Vacancies and inconsistent choices of coordinates

The [vacancy paper](vacancy/vacancy.pdf) proves the stronger local result proposed above. At each selected center require all actual centers in a sufficiently large ball to be close to one copy of $D_{16}^+$ or $E_8\oplus E_8$. No occupancy rule is imposed. The lattice can change from one selected center to another. The guaranteed volume is $16+\beta d_x+b_x/135-Cb_x^2$ per selected site inside $\sqrt3$, where $d_x$ counts missing contacts among the selected sites, $b_x$ sums squared excesses for all near contacts and $\beta>0$. All original unit balls are retained.

1. For a common ambient lattice each occupied center uses one cell and is incident to 480 vacancies. An incomplete vacancy with $1\le k<32$ occupied neighbors makes more than $k/32+0.01$ volume available after removing outside unit balls. For small $k$ use uniform projections modulo one. For large $k$ compare to a Gaussian with nonpositive correlations. Two [integer counts](vacancy/README.md) on different grids bound the probability of squared covering distance above 1.55 by 0.01. The unusual case in $D_{16}^+$ is a whole missing half-integer component. A cell with zero occupied neighbors then gives slack.
2. Count the truncated Voronoi volume of the actual set and express the change to this allocation as a transfer between sites. In a full reference the difference of two choices of transfer has zero divergence and zero total displacement over a period. Write it as the boundary of a periodic sum of triangles and subtract only the available triangles. This makes the transfers identical deep inside full regions, preserving every balance even across a cut.
3. Average over centers of large windows. A pair near a boundary has cost proportional to the reciprocal radius. Discrepancies are confined to bounded distance from deficient stars, so a fixed window size suffices however sparse the defects. The earlier stress argument for the change of Voronoi volumes absorbs small perturbations.

**Outcome.** Revisions `38ad2c8`, `0d2dcd4`. The test radius and tolerance are existential, and the proof is a draft. The previous density theorem for prescribed short distances already covers the density statement under this assumption everywhere. The additions are simultaneous sharp local allocations, the quantitative form of the surplus and the method for reconciling local choices. Still missing is any mechanism forcing arbitrary competing configurations to be approximated in this fashion.
### 21:27–22:00 · Exceptional distances and contact partners

The [partners proof](../solo16/annulus/partners/partners.pdf) reaches a sharp density bound with a restriction on squared distances below 10 and a test at dense contact sets involving 11.86. I am separating two obstructions to lowering 11.86.

* In the contact calculation, a scalar inequality allows a contact to have many partners at negative inner product near $-\sqrt 8$ and a few at an even more negative product. The projected partners ought to constrain each other. The [kernel proposal](cone/plan.md) includes the equation and a failed fit. A grid missed a violation near the boundary of the domain of triples. Revision `1538495`.
* In the energy calculation, if we impose the extra gap **throughout** the packing, we can reduce several charges. The [new proposition](marks/marks.pdf) assumes every squared distance below 11.75 between distinct centers is 4, 6, 8 or 10 and that every contact set has size at most 4320. The coefficient on unpaired contacts drops from 1.189 to 0.725, that on perpendicular pairs from 0.0002135 to 0.0000386, and that on the contact deficit from 0.52 to 0.06 before the shell correction. Revisions `d5589c4`, `33847bf`, `7e69ec3`.

The new part of the latter estimate uses seven spherical averages on spheres whose centers are shifted along an incomplete contact progression. They pay jointly for partners whose closest point is the endpoint and those whose closest point is the next one inward. A change to ten rows of an angular coefficient table reduces the charge on complete marked copies from 0.00031 to 0.000056. One side of a transition at squared length 16 was initially charged twice. [Two arithmetic checks](marks/README.md) now handle the limits separately.

**Next test.** A projected kernel fit looks viable at a global cutoff of 11.80. Enforce the matrix signs and polynomial signs over the entire domains, including the boundary. Keep track of whether the result uses the global gap or just the test on contact sets. The energy comparison alone does not establish density or the required contact bound.
### 22:00–22:15 · Projected partners

[The new paper](cone/cone.pdf) has two different cutoffs.

1. For a contact set on the sphere of radius two with all distinct products in $[-4,-15/8]\cup\{-1,0,1,2\}$, i.e. the 11.75 cutoff among those neighbors, $n\le4320$ and $n(4320-n)\ge4U$, with $U$ the number of unpaired contacts. At 4320 the set is antipodal, integral and a spherical 7-design. At 4319 it has just one unpaired member.
2. With separation two, when squared distances below 11.80 are constrained to 4, 6, 8, 10 throughout the packing, the density bound is sharp. The argument admits a sufficiently small positive tolerance. At zero tolerance there is also a direct finite-ball estimate with a term for the number of lost contacts.

The working construction used Chebyshev polynomials on the height interval and projected zonal kernels through degree four. In the numerical optimization I added violated Bernstein coefficients after each solve. Requiring a large uniform slack on the projected matrices can spoil the objective because many partners are close to the height cutoff. A slack on the order of $10^{-8}$ worked. Two exact checks after rounding gave the same margins on 16 rows. The primary method checked 90,446 off-diagonal coefficients and the second used adaptive subdivision and direct recurrence evaluation. [Replay instructions](cone/README.md). Revisions `2b09b4d`, `308db55`, `21fceae`, `71f0fdf`.

**Decision.** This improves the global distance test. The older 11.86 theorem remains useful because its extra condition is only among neighbors at high-contact sites. Try to close the gap between the contact and density cutoffs. Further numerical changes to the projected degree alone look unlikely to reach 10. The next important test is to exploit additional restrictions on triples or differences of contacts.

### 22:15–22:16 · Unrestricted bound

Both full calculations for the base certificate in progress at 21:07 passed. The larger integer subdivision had 40,748,528 nodes. The final fit from retained samples reproduced the export byte for byte. After radial comparison we have **0.022454232096732** for arbitrary packings and, with a different radial replacement, a finite allocation exceeding **10.4804543849323** per center in radius $\sqrt3$. [Reproduction and assumptions](share/README.md). Revision `a016fb2`. This still leaves a factor of about 1.527 to prove.
### 22:20–22:39 · Near sums, even and odd comparisons

The full cone replay with primary computations and tables, and the full partners replay with the earlier checks enabled, both passed. The proofs connecting the arithmetic to the theorems remain subject to review.

The [triple experiment](link/README.md) at the weaker 11.75 cutoff found little gain even after hypothetically removing all near sums of the form $x+y=v$ among the contacts. In the numerical optimization most of the largest negative products occur in groups of about 14 partners per contact with product close to $-2.93$. Pairs within each such group seem strongly constrained to product two.

For the energy comparison I tried retaining signed terms near the ends of contact progressions. A further improvement is to allow a degree-seven odd angular polynomial added to the existing degree-six even one. Opposite directions cancel the new part at every interior site. Its cost involves odd-degree discrepancies of the whole contact set. Sampled fits for endpoint costs at the low squared distances give around 0.39 for the signed even part alone and around 0.29 with both parts, compared with the rigorous 0.549 in the paper. There are also charges for the marks, the high partners and the discrepancies. An attempt to avoid all contact progressions by comparing only a single edge or two edges across an even middle term ran into infeasibility in several discretizations.

**Next tests.** Try a new two-shell comparison, allowing slack on the integral products for the difficult case with mostly unpaired contacts. Test a pointwise bound on marks from the tighter angular restriction, and look for other costs of having many partners near $-2.93$. Optimize the whole comparison before certifying individual constants.
### 22:40–23:01 · Separate paired contacts from unpaired ones

[This plan](directed/plan.md) combines three sets in the polynomial comparison, puts a price on a signed odd part of the angular table and restarts the radial tail at squared distance 22. In the first endpoint search I missed a case with only one odd term left. The corrected search gives about 0.133 on a coarse grid, with the angular estimate and endpoint calculation still to be certified.

The three-set calculation gave a **local inequality**. Under the 11.75 rule take $2\le\delta\le4320$ and use $\ell=.0007$, $\kappa=(480\ell-1)/72$ in the triangle correction. Then
\[
  \mathcal L + .11\delta+.18 U+.009(n-U)+
       (4D_e+2.05D)/4320\le 41.54\delta.
\]
[The primary check](directed/check_shell.py) passed, including 75,177 off-diagonal coefficients and the signs for degrees up to 22 in each of twelve rows. The smallest slack was 1.975 at zero unpaired contacts and deficit two. The row covering the most unpaired contacts at small heights needed degree five in both the heights and the projected zonal kernels. This is feasible because the shell that counts neighbors at squared distance six need only pay for the actual unpaired contacts on the near-opposite interval. The paired contacts use even polynomials with a different diagonal term. The new comparison only uses distances between members of the two shells at the one center.

**Next steps.** Check the arithmetic independently, supply the two small-deficit arguments, then test the low angular estimate, the lines and endpoint costs on the continuous domains. If they fit their combined budget this gives a new conditional density result. Keep the distinction between that target and the unrestricted bound.
### 23:01–23:24 · The 11.75 comparison closes

[Draft](directed/directed.pdf) · [Ten checks, data and search programs](directed/README.md). Local Git revisions `2e8a0a3`, `5321bd8`, `665871c`, `c75a7ae`, `75f477f`, `8214436`. Both implementations of each calculation passed and the full new replay with digests passed. The endpoint and shell fits reproduced the exported data. Independent review of the proof and its dependencies remains desirable.

* The sharp bound holds for every packing with all squared distances below 11.75 restricted to 4, 6, 8, 10. As before the stability proof permits a sufficiently small positive tolerance. The new cutoff now agrees with the contact theorem. The 11.86 condition on large stars uses different hypotheses and remains useful.
* The odd part changes the cost of having an endpoint. Its harmonic price can be kept low at the same time as the even price. One delicate case is when only the omitted endpoint in a shortened copy has a low term. At distances two or more sites out, a single inequality handles either the inward direction or the two actual directions together. For stops and transfers the radial price falls with distance from the endpoint. This saves another 0.02 in the budget per unpaired contact.
* Adding the shift $-7/4$ at radius zero reduced the number of boxes in the first endpoint check from 492537 to 7904 in the first case. Combined cost for the retained terms below 0.156, distant terms and other transfers below 0.017, budget 0.18.
* At deficit one the paired-line argument for no marks survives deleting one direction of a contact line from a full star. The other fourteen intact pairs in the root frame and the norm identity suffice.

**Decision.** Stop simply optimizing decimals for now. Try to exploit geometry that the successful local comparison still omits. In the numerical obstruction near $-2.93$ the neighbors of a contact form an almost saturated simplex. Two opposite clusters share an edge. Their projections into the fourteen-dimensional orthogonal complement of this edge cannot be independently chosen. Use the allowed products on their cross pairs, the rank restriction and the small available budget for intermediate products. Reassess also the unrestricted approach and structural alternatives.
### 23:24–23:41 · Coexistence of nearly extreme groups

**Reproduction.** The full [directed search](directed/README.md) from the discovery scripts gave identical bytes for the twelve shell files and both angular and endpoint files. The [cone replay](cone/README.md) and [earlier dependency replay](../solo16/annulus/partners/README.md) also passed through the primary and table checks.

**A structural lemma.** [New proof](cluster/cluster.pdf) · [Integer tests](cluster/README.md) · revisions `c798cc2`, `b7a8301`. For the squared distance rule below 11.58 among contacts, consider any $k$ distinct partners $x_i$ of a contact $v$, where $9\le k\le16$. The sum $-\sum v\cdot x_i$ is at most $4\sqrt{k(k+1)/2}$. The directions attaining equality for any such $k$ are linearly independent. At most eighteen directions reach this within $10^{-10}$ in the sum.

* At equality the products with all negative neighbors have a quantization rule. Between two extreme directions the rules force integral products with the other direction's partners. A dependence would imply an integer matrix with a rational nonintegral eigenvalue.
* Near equality there are still enough discrete restrictions to split the directions into orthogonal components with nonpositive products. The first calculation rules out singular components through size four, initially giving twenty as the count. The second test uses the partner sums against the positive dependence of a singular component. The Perron root must be within the original tolerance, a much stronger restriction than the one from comparing the directions one at a time. This rules out sizes up to six and gives eighteen.
* This does not yet separate the [sampled solution](link/README.md). The distribution of products over all contacts need not give this precision in any individual cap.

**Decision.** Seek an estimate stable on a substantially wider interval. First project the two sets of partners across a common edge to a fourteen-dimensional subspace. Compare the rank lower bound for the sum of squared cross products with the possible discrete distribution. Return to the missing volume for general packings after this test.
### 23:41–23:49 · A false shortcut in the projected count

**[Counterexample and a sharp trade in its family](link15/README.md)** · revision `5ca384e`. The two adjacent sets of projected partners admit cross angles outside the two most common numerical levels. A direct variance comparison does not yet rule them out. This suggested looking at the entire link through the contact being projected. For $v$ a contact, project all $x$ with $v\cdot x=2$ to $a=x-v/2$. Distinct projected products can include $-2$, the difficulty noted in the [old correction](../solo16/annulus/marked/README.md).

Ten six-element supports in fifteen coordinates with all pairwise intersections two admit 22 sign words per support of weights 0, 2 and 5. This gives **220 distinct lines** and refutes the proposed 204 bound. Taking all even words on some supports gives a sharp trade between lines and points in the family. The construction also gives 280 points on 184 lines or 320 on 160 lines. No change to the sharp conditional density results is needed. They do not use the shortcut.

## December 28, 2026

### 23:49–00:05 · Excluding all eleven examples in a large star

**[Paper for full sign blocks](link15/covering.pdf)** · **[One-sided extension](link15/patterns.pdf)** · [All arithmetic](link15/README.md) · revisions `ea4891e`, `8c1cd6a`, `2748b3f`.

* Take any collection of the six-coordinate patterns, with signs chosen separately, on supports covering all fifteen coordinates. The squared-distance rule below 11.40 among contacts implies a bound of 3884 on the size of the whole contact set. It can suffice to recognize just 88 projected contacts. This is on the favorable side of the 3900 threshold in the [weighted criterion](../solo16/annulus/weighted/README.md).
* In a full sign block, flipping two signs must preserve one of two residues. Two disjoint changes would require an element of order two. This pins down the projections of a prospective extra contact. The congruence method gives a short proof at 11.58. To handle the examples with no opposite pairs, split a sorted simplex times a height interval by each of the 22 sign restrictions. Two polyhedral computations with different word orders agree exactly on every count. Their tables also apply at 11.40.
* Compatible restrictions leave all but at most eighteen other contacts in three layers. The middle layer has at most 3049. Each of the outer two has at most 408. The remaining exceptional contacts split into a very high cap and at most two contacts from the discrete alternatives.

**Decision.** Return to the unrestricted problem. The missing step in the new exclusion is finding one of these patterns, or a more flexible substitute, in an arbitrary large star. The 220-line examples show that without extension constraints the local structure can be misleading. For unrestricted estimates, examine the dual weights of the full numerical search and look for missing relations between sharp local inequalities.
### 00:05–00:22 · A count on each edge and a count across edges

**Edge credits.** The [obtuse projection argument](obtuse/criterion.md) adds two ingredients to the unrestricted volume calculation. One is that there are at most sixteen directions with strictly negative mutual inner products in fifteen dimensions. The other is that at a fixed common-neighbor count the mean radius already forces some loss in the taper, even if a common radius estimate would still allow all those points. Revisions `432d186`, `d96ee85`, `bc2a896`. The first two candidates have passed the radial and long-edge checks. The short-edge and second full checks are still running.

**Diagnostic.** Scale to minimum separation one. The numerical weights for the first new searches correspond roughly to 7200 exact contacts. Each contact in the numerical picture has about 500 common contacts with the origin. A direct three-point test for this last number in dimension fifteen suggests a bound near 566. Restricting the distances in a pair test to the main numerical levels gives about 555. These are exploratory fits and would be insufficient even if made rigorous.

**Observation.** The picture also specifies how many pairs among these 7200 contacts are separated by each distance. For a common-contact set through one of them, a given pair can occur only a limited number of times as we vary the choice of the projection contact. More precisely, for a pair at squared distance $d$, every occurrence uses a further point near the origin and near both members of the pair. Project away from their span to get a bound depending only on $d$. This lets us penalize negative angular levels which are essential to the numerical solution. The projected rank restriction for $d$ just above 2 makes a substantial difference.

**Test.** On the grid of the second candidate at $e=.0095$, the weights suggest about 540 common neighbors within squared excess .0045. The overlap calculation on those weighted data gives about 492 before rounding. This identifies a constraint to add to the search. An actual packing would have to satisfy it, and the fit can change its angles when it is included. Check the continuous angular bound separately, then test the extent to which rearrangements avoid it.
### 00:22–00:56 · Three tests for arbitrary translates

**Unrestricted.** The [overlap correction](diamond/verification.md) now gives 0.022442370495276 in the primary verification, revision `8a85844`. The first fit failed near a kink. The second passed, giving simultaneous volume above 10.4859873350642 in radius $\sqrt3$. Fixed-point checks are still running.

**Lift to 24.** The [new draft](lift/lift.pdf), revision `76d7a4a`, tries to use the 24-dimensional optimum directly. Two positive semidefinite tests on every finite patch with just two distance thresholds suffice for the desired 16-dimensional bound. But they would force every periodic optimum to be a lattice, contradicting known examples if the tests were universal. Averaging the tests first works for some of the nonlattices. A sparse simplex example defeats even this version. The last theorem leaves a single inequality on the radial distribution. Its possible negative terms are confined to the first two intervals. Study that inequality independently.

**Reciprocal integrality.** Take any finite union of translates with common period lattice $L$. If $L^*$ has integral squared lengths, then $E=\sqrt2 L^*$ is even with $E^*$ of minimum at least two in squared length. I think every such $E$ has an even unimodular overlattice. Extend until maximal even, say $M$. If the discriminant group is nontrivial, harmonic theta series on its individual cosets, divided by the modular discriminant, imply that every nonempty positive-radius shell in each coset is a spherical 4-design. Here the weight-zero case uses the absence of roots in all nonzero cosets.

* Roots in $M$ are impossible since the second and fourth moments of their products would be in the wrong order.
* Otherwise the elementary Blichfeldt bound forces the shortest nonzero dual squared length $s$ into $(2,5/2)$. In its individual coset the products on this shortest shell can only be $s,s-2,s-3,s-4$. The fourth moment applied to their annihilating polynomial gives a strictly negative value, also impossible. This avoids calling on the earlier lattice draft or a more elaborate coefficient argument with vector Poincaré series.
* In the normalization scaled by $1/\sqrt2$, the packing is now a union of translates of $M$. Every difference of shifts must be a deepest hole. Either orthogonal sign rows or a totally singular binary space should give at most sixteen translates and all squared distances integral in these coordinates.

**Next.** Check this argument in detail. Investigate imposing integrality only on frequencies visible after summing the phases of all translates. This would test the distribution of the packing independently of the choice of period.
### 00:56–01:09 · From full reciprocity to the frequencies that survive

**[Five-page paper on reciprocal integrality](dual/dual.pdf)** · revision `d3d7818`. Both constructions work. A Dirichlet test on one period with $p(u)=u+u^2+14u^3$ gives a covering bound. Applying it at the midpoint of the shortest counterexample proves that it suffices to check reciprocal squared lengths below 12.5.

**New idea.** Pass to the autocorrelation, using the normalized physical coordinates $x/\sqrt2$. If the spectrum is supported on even squared lengths, the Fourier transform of the autocorrelation weighted by $\exp(\pi i|x|^2)$ is the conjugate weighted measure. Initially I tried also assuming integer squared distances in original coordinates. The theta series then has an orbit of size at most six and a valence argument removes the odd shells. But one can instead test the imaginary part of the weighted measure with a Fourier eigenfunction of eigenvalue one.

Put $a,b,c=\theta_2^4,\theta_3^4,\theta_4^4$. Integrate $\phi=b/(a^2 c^2)$ times the Gaussian along the arc from $-1$ to $1$. The pole of order two is allowed because multiplication by $\sin(\pi |x|^2)$ supplies a zero at the first contact. The resulting product $F$ is nonnegative on and above squared radius two and vanishes exactly at integers there. Its Fourier transform appears to have sign $-\sin(\pi |u|^2/2)$ with a strictly positive Laplace factor. In original coordinates this **allows the full closed spectral intervals $[0,1],[2,3],[4,5],\ldots$** and forces both spectra onto the endpoint grids. The remaining density argument can use the theta identities and a polynomial at the contact shell. Need to write and review the signs including the path orientations. For truncation to finitely many spectral intervals, try absorbing a Schwartz tail relative to the spatial stability deficit of the earlier modular paper.

**Failed local bound.** For the problem with integer squared distances alone, embed the centers scaled by $\sqrt2$ into an even lattice. On shells $2,4,6$ around a vacant site in these coordinates count centers $N_2,N_4,N_6$. The inequality $116N_2+16N_4+N_6\le512$ suggested by Barnes–Wall vacancies fails. Put two opposite vectors of squared norm two perpendicular to the [320-point code](link15/README.md) with its entries scaled up by $\sqrt2$. All pairings are integral and all squared separations at least eight, but the left side is 552.
### 01:09–01:17 · The spectral identity closes

[Eight-page paper](visible/visible.pdf) · [Checks and scope](visible/README.md) · revisions `8ad1052`, `60185ea`. The contour calculation works. The last theorem uses Theorem 8 and (6.5) from [the earlier stability manuscript](../solo16/modular.pdf).

1. If all visible squared frequencies lie in $[0,1],[2,3],\ldots$, the frequencies have integral squared lengths and all centers have even squared distances. Every center has exactly $224+65536\rho$ contacts for number density $\rho$, which gives $\rho\le1/16$ by the degree-seven contact polynomial.
2. If the Fourier transform of the actual center measure is a tempered complex measure supported on integral squared lengths, the packing is automatically periodic. After rescaling and translating, weighting the centers by signs from their squared lengths gives a signed measure equal to its Fourier transform. This makes the dual of the generated lattice a group of periods.
3. For the upper density bound and equality classification only a finite number of the omitted intervals is necessary. Delete endpoints of bad pairs before invoking spatial stability. The new nonnegative pair cost pays for each deletion. The cost equals a signed sum of spectral masses. A smooth truncation in frequency gives a spatial convolution that is small **relative** to the spatial stability deficit. This uses the identical shell counts at every reference site.
4. The resulting signed inequality holds for arbitrary finite patches with a boundary allowance. A counterexample to the conjectured density must have positive excess in a weighted sum on the omitted intervals. Sparse examples also have this excess, so simply imposing the opposite sign on all packings will not work.

**Unrestricted verification.** The second local check of the [overlap correction](diamond/verification.md) passed, revision `517b0b6`. Together with both radial checks it gives the occupied fraction at most **0.022442370495276**, still well above the target. For comparison the [immediately preceding base](obtuse/README.md) gives 0.022442641545794, revision `154029b`.

### 01:17–01:27 · Two counterexamples to the 24-dimensional reduction

[Updated paper, Sections 9 and 10](lift/lift.pdf) · [Search and both integer checks](lift/README.md) · revisions `bae00fd`, `5ad6082`, `3f5d1da`. The scalar test is false arbitrarily near equality. This supersedes the open question in the 00:22–00:56 entry.

* A small directional compression can move a pair from squared length exactly six to just below, with all contacts legal. The weight jumps at six, hence the strict violation for lattice and nonlattice examples. Uniform stretches miss this phenomenon.
* Tapering the left-hand contribution to make the weight continuous still fails. After a search over symmetric matrices with trace one, a half-integral table of length derivatives revealed a constraint on any radial gap cost that would be subtracted from the density allowance. Using the notation of Section 10, $1080\alpha+25380\beta\le1/2$ is necessary. The proposed rates fail by exactly $1/52$. The matrix in the paper keeps 2160 contacts fixed, stretches 2160 and contracts 8880 vectors on the next shell. Both enumeration programs give the same counts.
* The counterexamples concern sufficient criteria. None improves the density of Barnes–Wall. A weakened criterion would have to survive both the jump test and the rate test.

**Next direction.** Return to the spectral inequality. Try to make the finite-interval restriction more forgiving, and investigate whether reciprocal information on actual point sets yields constraints beyond the two-point linear program. Preserve the deformation matrix as an adversarial test of any proposed stability constants.
### 01:28–01:41 · A positive tolerance and a local result

[Short tolerance proof](neargrid/neargrid.pdf) · [Local density and rigidity proof](aperture/aperture.pdf) · revisions `8723dc0`, `89a1ee1`.

The signed spectral comparison allows intervals on one side of every positive integer. At high density can one shorten the forbidden intervals by a positive tolerance? I have reached a related result. In a sufficiently long finite range it suffices to keep the visible squared frequencies in small neighborhoods of integers. This allows errors on both sides, including the formerly forbidden side. A common proof allowing the entire half-intervals and a positive tolerance remains open.

* Take the kernel $K$ from the spectral paper and a smooth Fourier cutoff. Let $h$ be its convolution with the center measure. It is $Tf$ with $T$ a multiplier given by a sine times a cutoff and $f$ bounded. Moreover $\|h\|_1$ is controlled by the local deviation from the references. On the neighborhoods that matter, localize $\int h^2$ before moving one copy of $T$ across. The price for moving past the cutoff becomes small **relative to that deviation**. Now $Th$ has an extra sine and the energy from a small neighborhood of each integer squared frequency can be absorbed.
* The weighted version takes a positive averaging kernel about each point. It gives a sharp bound on a smoothed center count, without a boundary term, and an error from a smooth finite-range multiplier supported at a positive distance from all integer spheres.
* If the distributional Fourier support stays close to the integer spheres through that finite range, the upper density is at most the proposed optimum. With a punctured gap at zero the equality conclusion forces a periodic reference everywhere. This excludes even isolated defects at the optimum. Care is needed with Fourier support in the sense of distributions, since support alone does not annihilate derivatives concentrated on a sphere.
* Both proofs use the local stability inputs from [the earlier modular bound](../solo16/modular.pdf). Their cutoff and tolerance are existence results only.

**Next.** For exact distributional support on the integer spheres, try to bound the exceptional volume even at lower densities. If a Schwartz convolution $T$ has multiplier vanishing there and $g$ is a bounded smoothing of the centers, then $T^N g=0$ for large $N$ by the finite order of a tempered distribution. The weighted norms of consecutive powers obey a recurrence by self-adjointness, giving an $O(R^{-2})$ bound on the mean square of $Tg$. Investigate the arithmetic and the number of periodic models that can occur. Keep separate the target of a proof with no spectral restriction.
### 01:41–01:50 · Spectral support, arithmetic and priorities

[Integer spectral support paper](shells/shells.pdf) · revision `86b72d3`. The mean square estimate works. If $T^Ng=0$, the weighted $L^2$ norms $a_j$ of consecutive powers obey $a_j^2\le a_{j-1}(a_{j+1}+Ca_j/R)$. Starting with the last nonzero term gives $a_1\le (N-1)Ca_0/R$. This gives exceptional volume $O(R^{14})$ and uniform number density from a separate frequency gap at zero. The limiting periodic models have a finite description, with an even spanning lattice $\Gamma$ and periods $2\Gamma^*$. Their contact sums are scalar by harmonic theta series. Pairing this identity with a basis vector and its dual, and using antipodality, shows $8192\rho\in\mathbb Z$. The exact classification of the density list and the possibility of defects below the optimum are open.

[Two-translate test](center/README.md) · Adding extra angular degrees on the axis did not change the diagnosis at the lower endpoint. In seven solves both sampled objectives crossed the target with constraints still to add.

**Next direction.** Try to combine the signed spectral intervals with a positive tolerance, see [priorities](QUESTIONS.md). Also look for information that uses actual discreteness of the center measure in the integer-support problem. Keep the two-point obstruction in mind. A proof for arbitrary packings needs input on configurations beyond positive radial pair statistics.
### 01:50–02:15 · A common strain inequality with explicit constants

[Deformation paper](korn/korn.pdf) · [Checks](korn/README.md) · revisions `2d7dbe4`, `b3a1d5c`. This addresses the question of an explicit neighborhood in which a competitor cannot increase density, including nonlattice examples and placement fields with no periods.

* A full contact test with error measured on **vectors** gives radius $1/8$ after polar alignment for periodic packings in arbitrarily large supercells. The period lattice may also deform. Below that radius equality forces a rigid motion.
* At a vacancy use its 32 occupied neighbors on 16 orthogonal axes. Even displacements on each pair are controlled up to a common translation by the longitudinal edge changes. The odd part on all axes is a matrix controlled up to an infinitesimal rotation. Extend the displacements by zero on the vacancies and convolve with the roots, weighting each by its position vector. This recovers the odd matrix on every vacancy. Each Fourier coefficient of the convolution has rank at most one, so at least half the total squared norm survives symmetrizing. This proves an explicit discrete Korn inequality. The affine part has a larger constant than the periodic fluctuations, enough to control the negative term in the log determinant.
* For placements with no periods a fixed alignment suffices through error $1/10$. Pass to expanding cubes on which the placement admits an affine approximation with sublinear error. Use a cutoff to apply the discrete inequality and an averaged fourth moment estimate to allow rotation. Almost every derivative of a rescaled limit has determinant at least one. At equality the rescaled limit on the tested region is a rigid motion, and the mean-square contact error there tends to zero after one rotation. A separate argument joins the two components of the marked graph for the checkerboard case.
* The proof assumes a global correspondence of sites. An important next problem is to allow missing sites, especially for controls only on patches. The earlier vacancy theorem has existential tolerances and applies to a different hypothesis.

**Other directions.** I did not see how to control the linear spectral leakage simultaneously near all the endpoints and over the full allowed intervals. Near squared frequency one the references have zero amplitude, allowing small leakage there by the relative tail argument. For a finite model of genuine configurations, take arbitrary subsets of the sixteen-dimensional grid of step $1/\sqrt2$ with period four steps in each axis. A short Fourier table looks able to prove the sharp bound except for certain differences at squared distance seven. Write out and check the table, retaining a credit for squared distance five. The continuous and discrete problems with no distance conditions remain open.
### 02:15–02:19 · A finite Fourier calculation

[Three-page paper](quarter/quarter.pdf) · [Two exact checks](quarter/README.md) · revisions `c9aae6b`, `17c33c4`. Suppose the sites belong to the step $1/\sqrt2$ grid with a four-step period in each coordinate. Use all subsets of the finite group, not just subgroups. The sharp upper density bound holds when four times the mean count of neighbors of three types at squared distance seven is at most 37 times the mean count at squared distance five. At equality the zeros of the Fourier table give the spectral hypothesis of the earlier theorem, hence an exact classification. Rounding gives a version for continuous perturbations. The optimization on the entire finite group appears insufficient for an unrestricted sharp inequality on the grid, with an objective about 3326.55 and a target of 4096. Dropping the longest periods by simply interpolating the table misses positivity.

### 02:19–02:27 · Any subset of sites in an affine lattice

[Paper](holes/holes.pdf) · [Checks](holes/README.md) · revisions `6870f41`, `40e9bb1`. For any subset of an affine image of $D_{16}^+$ or $E_8\oplus E_8$, allow its singular values within $t$ of one and move any of the chosen sites by up to $W$. If the new sites have separation two and $\sqrt2\,t+W\le1/50$, then their number density is at most $1/16$, including for nonperiodic choices. In the periodic proof the log density loss controls the squared strain, the shortage of selected sites, and the sum of squared changes on marked edges.

* For $k$ occupied neighbors by root steps at a vacancy, let $r=32-k$. The number of unpaired vectors is at most $3r$. The sum of the root vectors has squared norm at most $2r$. The frame operator is dominated by four times the identity with trace deficit $2r$.
* Use all pairs of occupied neighbors and subtract the opposite and product $-1$ cases. The centered quadratic formula leaves the trace of the square of a rank-one Fourier field. The global sum of this term equals the sum of squares of its trace, even with arbitrary missing sites. The remaining errors are charged to $r$. The test of the numerical coefficients checked 1543 triples of parameters.

### 02:27–02:39 · Changes along the roots, without a common affine approximation

[Paper](roots/roots.pdf) · [Arithmetic](roots/README.md) · revisions `da4e033`, `1c9260d`. Replace the bound on absolute displacements by an explicit bound along nearest lattice steps. This allows unbounded displacements even after subtracting an affine map. Any subset can be used, with or without periods. The new constants are small, especially for $E_8\oplus E_8$. The question of forcing suitable labels remains open.

* At two adjacent vacancies, the deficit from four common occupied neighbors sums over one star to exactly $60r$. This transfers first moments, with the right sign for density after allowing a small multiple of the total deficit. To transfer quadratic estimates, extend the displacement to each full vacancy by the mean on its 32 occupied neighbors. The cross polytope estimate gives local agreement with a skew matrix up to a mean square bounded by the longitudinal changes. The common neighbors transfer this control to the longitudinal changes on all root steps.
* Triangles of roots give an explicit discrete Korn inequality within an irreducible factor. Mixed changes for the two-factor case need a different argument. Control second differences by moving parallel steps to ones that land at occupied points. The resulting near-linearity of the displacement increments at each site forces the full field of increments to be close to a linear map there. Apply the rank-one Fourier estimate to control its possible rotations.
* To pass from arbitrary occupation to a density bound, take a rescaled limit of the full placement and the occupation measure. At each differentiability point, align the limiting affine map by rotation. Repeat a smaller cube, tapering the displacement in an empty strip whose relative width tends to zero. The resulting period bound implies the limiting Jacobian dominates sixteen times the local fraction used. Integrate over the preimage of a ball.

**Next tests.** Try to go beyond the label assumption. The contact-graph hypotheses for arbitrary packings are still restrictive. The known sharp local volume for nearly perfect sites gives a route to estimates on a mixture of better and worse neighborhoods. Seek new information on unstructured packings, including unrestricted Fourier or volume improvements and large contact sets. Revisit the other directions after this geometric work.
### 02:43–03:00 · Resolving the two questions about spectral support

[Interpolation of squared magnitudes](chirp/chirp.pdf) · [Guide](chirp/README.md) · revision `39fe28c`. The exceptional regions in the earlier integer-support estimate can now be ruled out. In fact it suffices for the distance of the squared frequencies to the integers to tend to zero at infinity. For full integer support the proof does not use a coset theorem.

* Smooth a translation bounded measure, apply the quadratic Fourier multiplier at time $t$ and consider the rescaled squared magnitude. At time zero this recovers the squared masses of the atoms. At each nonzero time the Fresnel kernel turns the expression into a correlation with a bounded measure as its transform up to a vanishing distributional error. The variation and error estimates grow only polynomially in time. When the limiting residues modulo one at high frequencies miss a translate of themselves, one can interpolate the squared magnitudes at zero from the nonzero times. For counting measures this forces their distributional Fourier transform to be a translation bounded measure. A coset theorem and recurrence give a finite union of lattices and recover the same spectral constraint everywhere.
* The argument uses a gap in differences of squared frequencies. The entire interval $[0,1]$ already has differences covering the circle modulo two. For this obstruction try the complex amplitudes directly. The quadratic phase in the output is no longer canceled. The key is to show that the amplitudes can be large only on finitely many rational grids.

[Alternating spectral intervals](intervals/intervals.pdf) · [Plan](intervals/plan.md) · [Exact diagnostics and audit](intervals/README.md) · revisions `415c024`, `2a2aad3`, `e511165`. The second approach works in dimension sixteen. The full alternating spectral condition forces periodicity and both integrality statements at every density. Combining the result with local volume estimates now proves the sharp upper bound under the exclusion of finitely many intervals $(2j-1+\epsilon,2j-\epsilon)$. This resolves the Fourier target of the 02:43 plan. The sizes are existential.

* A signed pair inequality on the autocorrelation measure shows that every invariant probability limit is concentrated on periodic models. Sparse defects could be invisible in these limits.
* The complex amplitude identity detects each center, even one isolated far from all others. At least one of a bounded list of quadratic phases on the packing must correlate with its linear character. An estimate on almost orthogonal vectors produces finitely many anchor sites. For each center its difference from some anchor, divided by one of the times, has a fixed positive ordinary Fourier amplitude.
* Large amplitude implies membership in the dual period grid of a positive fraction of the limiting models. Countability of the relevant intersections gives a covering of all sites by finitely many grids. On each, the quadratic phase is periodic up to a character. This puts the occupancy indicator in the Fourier–Stieltjes algebra, and Cohen's idempotent theorem gives the coset structure. A final sign test gives common periods.
* The cyclotomic checks passed on the two parity grids of a nonlattice example for 48 times. The greatest remaining question in the broad programme is what might enforce a density cost for energy inside the forbidden intervals. Pure two-point positivity cannot do this in general.
### 03:01–03:30 · A joint exclusion for the two groups in the contact calculation

[Proof](disk/disk.pdf) · [Verification and diagnostic](disk/README.md) · revisions `86f5753`, `52a57ae`, `2f2cd22`, `2212813`. Under the distance condition below squared length 11.40 at a contact set, take one direction $v$. If there are fourteen others with $2.90\le -v\cdot x\le2.95$, then there are at most **230** with $1.875\le-v\cdot y\le1.90$. The earlier sampled relaxation placed means of about 14 and 300 in the two groups. Projection past one to three partners alone gave weak numerical limits. The useful simplification was to take all fourteen and exploit integrality in the plane left over.

* Their Gram matrix is $2I+2J$ with at most two disjoint pairs reduced by one. Products of each $y$ with these vectors are integers. The nonintegral pairs among the $y$ are a matching, so each incompatible pair of projection classes consists of singletons and costs at most two. The other classes have residual inner products fixed modulo $1/2$. Fixing the direction of one residual gives finite lists for all the others.
* Within a class, fixing the entries at the exceptional pairs and the positions of zeros and negative letters gives a binary code of minimum distance eight. Both this and a dispersion inequality with fixed column totals matter. Subdivide the disk of possible projections of $-v$. The remaining component has squared length bounded by a weighted variance. Use it to center a smaller ball for each class. Two integer implementations passed independently with different type orders, variance bounds, and graph searches.
* Refit the sampled triple moments with integer possibilities for the high count and the conditional first two moments of the other count. The middle diagnostic improves only from 0.459707 to 0.454776, still positive. A mean of about three partners moves to product $-2.87$. This route needs a broader method before it could improve even the conditional density proof. The actual theorem concerns each single direction.

**Next stage.** Give priority again to unrestricted upper bounds. The alternating frequency result resolves a previous theoretical target but imposing any extra spectral rule leaves an essential gap. Look for an independent global constraint, in particular on the realized distributions of overlaps in the four-point bound.
### 03:31–03:46 · A new weighted inequality for arbitrary packings

[Proof](rank/criterion.md) · [Constants](rank/check.py) · revisions `dac0a6c`, `2b162c8`. Look at the pairs making a large contribution to the last unrestricted bound. One cluster in the numerical fit is near normalized squared distance 1.61, with an apparent demand for around 95 common neighbors. Projecting perpendicular to the pair gives a code in dimension 15 that would need to be almost a two-distance set. A test with opposite edges of quadruples interchanged was too sensitive to blurring the distances. The other important cluster is just above squared distance two. This one is more tractable.

* In an affine dependency the positive and negative parts agree after taking vector sums. The square of this common sum is nonnegative. It controls the weighted mean of the radial excesses, with weights given by the absolute values of the dependence coefficients.
* Take a Gaussian combination of an orthonormal basis of all dependencies. The weights on averaging are proportional to the square roots of the diagonal entries of the orthogonal projection. The largest entry is bounded by the fact that nearly nonpositive inner products force the operator norm of the Gram matrix to be small.
* This proves a weighted count of at most sixteen from squared distance 2.01525 on, with the original quadratic taper through excess .01. The old strict obtuse argument needed more than 2.0202. The new density proposal of 0.022439965363899 before radial replacement is under verification.

**Next tests.** Set the weight in the angular bound to a linear function of the radial excess, so the sum of squares in the addition theorem can be evaluated directly. A useful extension would let the width of the support vary with the squared distance between the endpoints. Try this before trying to improve the projected count by another fraction of a neighbor.
