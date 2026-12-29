# General sphere packing in dimension sixteen

**[One-page map of results and hypotheses](map.pdf)** · **[Research notebook](NOTEBOOK.md)** · **[Open questions and priorities](QUESTIONS.md)**

Work on branch `research/solo16`, beginning at `5237a8e` on 27 December 2026. Research in progress. See the [earlier reading guide](../solo16/highlights.pdf) and [proof index](../solo16/README.md).

The [unrestricted density bound](flat/README.md) is **0.022428351631302**. The target $\pi^8/(16\cdot8!)$ is about **0.0147081644**. The unrestricted problem is open. The papers below are research drafts. The results that use the [companion lattice theorem](../solo16/single/README.md) depend on its independent review.

**[A convex hull obstruction to arbitrary replacements](replace/hull/hull.pdf)** · [Hypotheses and two exact checks](replace/hull/README.md). Each genuinely new center must be in the interior of the convex hull of deleted centers within two, with a margin of at least one hundredth of the distance to the initial packing. The local deleted set has width above 0.03 in every direction. This covers all periodic references of number density $1/16$ with even squared distances, with no bound on the number of changes.

**[A signed partition of unity and local oscillations](defect/cardinal/cardinal.pdf)** · [Hypotheses and checks](defect/cardinal/README.md). A weighted count is one everywhere on the periodic even equality examples, and at most one at each center of any packing. Constancy characterizes those examples. Any density excess must be paid for by a positive volume of peaks above one with a nearby dip below one. This remains true with fixed positive tolerances and even for a test truncated to a sufficiently large ball.

**[A price for every additional center](defect/color/block/block.pdf)** · [Tests and proofs](defect/color/block/README.md) · [Geometry of the first shell](localcell/first/first.pdf). From any packing choose a subset with even squared distances. Count each of these centers as one and all remaining centers as one quarter. The weighted upper number density is at most $1/16$. If the selected subset lies in an integral lattice the weight for the rest is one sixth. If each selected center carries the Barnes–Wall contacts in any orientation the weight for the rest is one twentieth. The other centers need only obey ordinary separation.

**[A sharp contact bound on the reciprocal grid](sparsegrid/kiss/contacts.pdf)** · [Hypotheses and checks](sparsegrid/kiss/README.md). Every site of a packing on the reciprocal Barnes–Wall grid has at most 4320 contacts. With 4320 the contacts have zero sum and scalar second moment. With 4319 both equations are restored by adding the negative of their sum, of length two. Separation of the added point remains open.

**[A bound on arbitrary pairings and an equivalence](defect/transport/transport.pdf)** · [Hypotheses and proof guide](defect/transport/README.md). For separated lists of positive density, the mean distance to the integers in any matching of inner products is controlled by the root mean square on all pairs. The resulting density estimate for general packings is linear in the root mean square error for products of differences. Improving to any smaller order, even without the stability term, is equivalent to proving the sharp bound for arbitrary occupancy on the full reciprocal Barnes–Wall grid.

**[Short edges and the cost of deleting centers](defect/color/cross/cross.pdf)** · [Tests and proofs](defect/color/cross/README.md). Independently translated and rotated Barnes–Wall pieces suffice at squared separation 5.125, pieces of arbitrary integral lattices at 5.3. Up to five weighted tests allow a low count in place of geometry. At squared cutoff six, only connected sets of average weighted degree over 4220 and minimum weighted degree over 2110 need further recognition. This version can be tested locally.

**[Arbitrary subsets of integral lattices](defect/color/color.pdf)** · [Hypotheses and review notes](defect/color/README.md). At separation two, arbitrary occupancy on any integral lattice obeys the sharp upper bound. Even independent choices of integral lattices near the packing in each sufficiently large ball suffice. The proof uses a second modular Fourier pair with a different sign and permits any number of colors or a local matrix test. The sharp upper bound under the global conditions is analytic and independent of the optimality proof for lattices.

**[Robust bounds for first exceptional products](defect/pivots/pivots.pdf)** · [Constants and proof guide](defect/pivots/README.md). The bound of 64 rows survives approximate agreement with integers in the earlier rows of each witness column. For general norm-bounded lists the exponent in the tolerance is best possible.

**[A local distance test through 11.6](defect/shorter/shorter.pdf)** · [Hypotheses and checks](defect/shorter/README.md) · [First nonintegral products](defect/order/order.pdf). The sharp bound holds with squared distances below ten restricted to four, six and eight, and the gap $(10,11.6)$ imposed only between contacts at roots with more than 3900 contacts. In a contact set with products in $[-4,-1.8]\cup\{-1,0,1,2\}$ there are at most 4320 contacts and at most $n(4320-n)/150$ without opposites.

**[A maximum of sixteen at a signed axis](sparsegrid/halves/axis/axis.pdf)** · [Hypotheses and checks](sparsegrid/halves/axis/README.md). The mixed count on the reciprocal grid now allows all distances among the outer points. In finite sets, the maximum charge per pair at squared distance five drops from 438 to 102, in units of 131072 per center.

**[One forbidden distance on the reciprocal grid](sparsegrid/halves/one/one.pdf)** · [Hypotheses and checks](sparsegrid/halves/one/README.md). Arbitrary occupancy without periods is sharp when squared distance five is absent, or its pairs have vanishing density. The last exceptional case of the two-distance proof splits into two blocks. Integer certificates resolve all 2086 tests.

**[Paying for mixed shell excess](sparsegrid/transfer/transfer.pdf)** · [Hypotheses and checks](sparsegrid/transfer/README.md). Each pair at squared distance five counts twice as an inner pair and seventy times across the inner and outer shells. This gives a sharp bound on the reciprocal grid under a local coset condition.

**[A sharp grid theorem without squared distances five and seven](sparsegrid/halves/halves.pdf)** · [Hypotheses and checks](sparsegrid/halves/README.md). All sites on the reciprocal Barnes–Wall grid are available with no periods required. A shared coordinate gives a sharp count. The proof quantifies the price of exceptional pairs and permits seven outside one family of local configurations.

**[Optimal systems of 256 real lines](sparsegrid/star/maximum/maximum.pdf)** · [Hypotheses and checks](sparsegrid/star/maximum/README.md). Every system with absolute cosines at most one third comes from a pair of partitions of binary words. Every one occurs at a hole of a periodic packing of Barnes–Wall density, and only one type fits in any lattice packing. The same list classifies maximum separated subsets of the second shell of Barnes–Wall.

**[A linear estimate with sparse directions and scales](defect/cone/cone.pdf)** · [Hypotheses and proof guide](defect/cone/README.md). One may test the alternating intervals below using only a finite number of bands of lengths comparable to the window radius in an arbitrarily narrow cone. The conclusion includes a common grid with dyadic squared distances when each site has few failures and density is near or above the target.

**[A linear estimate for alternating distance intervals](defect/wide/wide.pdf)** · [Hypotheses and dependencies](defect/wide/README.md). If at every site a sufficiently small fixed fraction of partners have squared distance between $4j+2+\epsilon$ and $4j+4-\epsilon$, the sharp bound holds up to a boundary error. Each site failing that test contributes a bounded cost, giving an error per site linear in the fraction of exceptional pairs. Near or above the target density, the maximum degree hypothesis gives a common grid to within inverse radius.

**[Local stability on the 136 even classes of the reciprocal grid](sparsegrid/even/even.pdf)** · [Hypotheses and checks](sparsegrid/even/README.md). The sharp bound holds without periods on these classes. The paper gives a correlation inequality on all 256 classes and a proof that every periodic equality pattern with even squared distances generates a lattice containing a copy of Barnes–Wall.

**[A linear cost for exceptional pairs](defect/linear/linear.pdf)** · [Hypotheses and constants](defect/linear/README.md). In a large ball, count the fraction of ordered pairs whose squared distance fails a near-even test. The excess volume claimed by the centers, per site, is at most a constant times this fraction plus a boundary term. A single rigid motion suffices to round all but a proportional fraction of sites to one grid. The constants are explicit and extremely conservative. The proof leaves open how to obtain the pair condition from density.

**[An upper bound of 7026 for the kissing number](angular/record/kiss.pdf)** · [Replay](angular/record/README.md) · [Verification](angular/record/verification.md) · [Search](angular/search/README.md). Two integer subdivision programs check the same certificate for arbitrary contacts. This uses a [sharper bisector inequality](angular/record/rank.md) with the method and starting parameters of Alexey Kravatskiy, whose bound of 7117 was the benchmark used in the search. This concerns neighbors of one sphere. The [weighted test](angular/plan.md) indicates that a significant further idea is needed for packing density.

**[A sharp bound on all 2048 parities with four-step periods](sparsegrid/paired/paired.pdf)** · [Hypotheses and checks](sparsegrid/paired/README.md). Arbitrary occupation allows at most 1,048,576 of 134,217,728 sites. Equality forces all 31 translations by twice an affine word in integer coordinates, and all squared distances even in unit ball coordinates. The scalar Fourier bound on this group leaves a strict gap. The proof now permits the doubled cell with periods $4D_{16}$, recovering the original periods at equality.

**[A contact test on all 2048 parity words](sparsegrid/flow/faces/faces.pdf)** · [Hypotheses and checks](sparsegrid/flow/faces/README.md). With no periods required, this proves a sharp bound for arbitrary occupation over 1152 parity words. With all 2048 allowed, any excess in density is bounded by the abundance of certain contacts.

**[A sharp bound with 928 parity classes](sparsegrid/flow/flow.pdf)** · [Hypotheses and checks](sparsegrid/flow/README.md). Arbitrary occupation of the affine and bent classes on the integer grid scaled by $1/\sqrt2$ obeys the sharp upper density bound. The proof uses two signed subset problems with exact answers 16 and 96. A missing neighbor inequality gives a local exclusion and a dichotomy for periodic equality.

**[A bound on common near contacts](determinant/bands/bands.pdf)** · [Hypotheses and checks](determinant/bands/README.md). Two centers in a band of separations can have at most 77 common near contacts under restrictions on their mutual distances. The angular test in the proof allows 93 vertices if one uses just the stated harmonic relaxations. The [stability argument](determinant/stable.pdf) gives a quantitative version of the integrality condition for sets with few distances in arbitrary dimension.

**[Finite changes of Barnes–Wall](replace/replace.pdf)** · [Hypotheses and checks](replace/README.md). Deleting 5000 balls permits at most 4782 genuinely new ones, at arbitrary real positions. Every nontrivial exchange through 5521 deletions loses balls. The same holds for any periodic reference of number density $1/16$ in $D_{16}^+$ or $E_8\oplus E_8$. Page 2 handles an unbounded number of small components. Proving no gain for arbitrarily large connected changes to Barnes–Wall would settle the general problem.

**[How many deleted balls must touch?](replace/edge/edgecost.pdf)** · [Hypotheses and checks](replace/edge/README.md). Arbitrary finite changes need more than 100 touching pairs among deleted balls per genuine insertion. The sharp bound follows for infinite changes with mean degree at most 200.7 among deleted sites, or under a maximum degree of 200 allowing small movements of the retained sites. Clearing a large region can violate these conditions.

**[A uniform gap for the full three-point bound](uniqueness/cyclic/triples.pdf)** · [Rational input and two checks](uniqueness/cyclic/README.md). Even with cyclic sums and no radius cutoff, the Euclidean three-point bound of Cohn, de Laat and Salmon, Definition 2.2, exceeds 1.032 times the Barnes–Wall density. This limits a proof method. [A geometric test on the contact configurations](round/rigid/rigid.pdf) rules out realization of the particular witness, even as a weak limit. That test uses a rigidity estimate for nearly balanced directions in any dimension. A second [five-page argument](uniqueness/minor/minor.pdf) reduces a distance matrix modulo 399 and contradicts the required common contact counts directly. A [shorter argument](uniqueness/allradii/allradii.pdf) gives a 2.4% gap under the pointwise sign in their Theorem 1.1.

**[One missing neighbor in dimension sixteen](round/missing/missing.pdf)** · [Hypotheses and checks](round/missing/README.md). If a nonempty subset has 4319 contacts per site within it with integral products, all additional admissible sites fit simultaneously. Filling them gives the unique maximal extension, periodic with 4320 contacts at every site and number density $1/16$. For sufficiently small positive errors the entire packing still obeys the sharp upper bound.

**[Quantitative rounding at one center](round/round.pdf)** · [Scope and rational checks](round/README.md). With 4320 neighbors, squared radii within $10^{-5}$ of four and mutual products within $10^{-5}$ of integers, the rounded Gram matrix is realized by a spherical 7-design. For 4319 half the tolerance suffices and the missing opposite completes it. No period assumption.

**[A sharp result through rank nine for the short labels](reflectcode/sumfree/counting/counting.pdf)** · [Hypotheses, remaining cases and checks](reflectcode/sumfree/counting/README.md). Above quarter occupancy, a binary packing has the sharp bound when the short vectors span at most nine dimensions modulo twice the ambient lattice. The case with an odd relation has volume per site above **16.08** independently of lattice optimality. Section 7 gives results without period assumptions. Section 8 lists five remaining ranges for the shortest odd length, rank and count.

**[A common stretch and the case of fifteen labels](reflectcode/singleline/fifteen.pdf)** · [One short pair](reflectcode/singleline/singleline.pdf) · [Hypotheses and checks](reflectcode/singleline/README.md). Above $793/2048$ occupancy in every binary rank the bound is sharp with even squared distances at equality, using the companion lattice result when no odd relation exists. Above one quarter a four-label relation forces an exact signed relation between its four short vectors. For six independent translates in rank five the new certificate forces at least 27 short lines on the fifteen four-set labels at the target density or better.

**[An all-rank binary criterion](reflectcode/folded/folded.pdf)** · [Hypotheses and checks](reflectcode/folded/README.md). Above $26333/65536$ occupancy, or above one quarter with ten lines of squared length at most 2.001, a binary packing satisfies the sharp bound and all equality distances have even squares. Uses the companion lattice result. The covolume bounds and the classification on all 65,535 index-two extensions of Barnes–Wall are independent of that result.

**[A second sharp grid](sparsegrid/eight/eight.pdf)** · [Proof and checks](sparsegrid/eight/README.md). An arbitrary subset of half the Barnes–Wall lattice with twice-dual periods admits at most 256 sites per cell. The two-shell Fourier test gives a penalty for every pair whose squared distance fails to be even. A short Python calculation and the full transform on 16.8 million classes agree.

**[All 34 partitions into four coordinate blocks](blocks/mixed/README.md)** · [Combined theorem](blocks/mixed/mixed.pdf) · [Puncturing four odd blocks](blocks/mixed/oddblocks.pdf) · [Earlier 27 cases](blocks/symmetric/README.md). Sharp density and even distances at equality for all partitions into at most four blocks with periods $2\mathbb Z^{16}$ and half steps within blocks. Six integer three-point tests and a count of uncovered positions after puncturing finish the proof. The full half-step grid remains open.

**[All 21 partitions into three blocks](blocks/README.md)** · [Three-point certificate for 4+4+8](blocks/last/last.pdf) · [Earlier pair proof](blocks/blocks.pdf). With periods $2\mathbb Z^{16}$ and half steps by coordinate block, every partition into at most three blocks has the sharp bound of 4096 points. Equality forces all squared distances even. The last case uses an additional graph on the words and a check of 105 planes.

**[Perfect forms for a fixed binary code](reflectcode/perfect/perfect.pdf)** · [Hypotheses and checks](reflectcode/perfect/README.md). Local minima are perfect and strictly eutactic on allowed contacts. The entire ambient metric need not be integral even at a global optimum. Two explicit codes have minimum ambient covolume one half using the lattice theorem, including one at $2013/2048$ of Barnes–Wall density.

**[Ten short directions](reflectcode/ten/ten.pdf)** · [Proof and checks](reflectcode/ten/README.md). Ten antipodal pairs of squared length at most 2.0008 in a lattice without short triangles force covolume above 6.0281670014. This covers the remaining six-site case whenever one of its six slices has ten such pairs, in particular whenever the ambient lattice has at least 35 in total.

**[Thirteen short directions](reflectcode/layers/layers.pdf)** · [Proof and checks](reflectcode/layers/README.md) · [Distorted full frames](reflectcode/frame/frame.pdf). If a lattice has no triangle of three distances below two and has thirteen antipodal pairs of squared length at most two, its covolume is at least eight, sharply. This gives the desired bound for any separated subset. A projection to eight dimensions and a Fourier test on shifts and their doubles give the two cases.

**[Deforming contact designs](stretch/stretch.pdf)** · [Hypotheses and checks](stretch/README.md). For every even-distance periodic equality model, a linear change with ratio of extreme singular values at most 1.86 cannot improve density. Ratio 1.80 works with errors of 0.01 on each contact, including nonperiodic placements.

**[Lattices without short triangles](reflectcode/sumfree/sumfree.pdf)** · [Proof and checks](reflectcode/sumfree/README.md). Without the thirteen short directions, covolume still exceeds 4.2811995996. This handles every binary rank for occupancy in $(1/4,4.2811995996/16]$.

**[Two added translates](reflectcode/twoextra/twoextra.pdf)** · [Proof and checks](reflectcode/twoextra/README.md) · [Rank-five reduction](reflectcode/rank5/README.md) · [Even optima](reflectcode/primal/README.md). Seven plus two has volume per site above 16.19. Only a six-element affine basis remains in binary rank five. There are now restrictions on its [short vectors](reflectcode/bands/README.md) and [deformations](stretch/README.md).

**[A packing lattice between periods and span](reflectcode/sandwich/sandwich.pdf)** · [Code verification](reflectcode/sandwich/README.md) · [Counterexample to a uniform gap](reflectcode/limit/README.md). Every classified periodic equality model for even squared distances passes the subspace test. A single rank-six code fails the test arbitrarily close to equality. The proof includes a relative linear complement for every sixteen-point tile of a finite binary vector space.

**[Five translates with reflection symmetry](reflectcode/five.pdf)** · [Hypotheses and checks](reflectcode/README.md). For an affine basis in a quotient of binary rank four, volume per site exceeds 16.03 in every metric. With the earlier lattice result this gives the sharp density bound in the reflection class for at most five sites per primitive cell, or when all short forbidden labels span dimension at most four.

**[Joining pieces of a lattice](localcell/pieces/pieces.pdf)** · [Hypotheses and checks](localcell/pieces/README.md). Arbitrary subsets of different rotated and translated Barnes–Wall lattices obey the sharp density bound if sites from different pieces are at squared distance at least 6.8. Missing contacts give a quantitative surplus in the finite volume bound.

**[Eight missing contacts](localcell/contacts/contacts.pdf)** · [Hypotheses and checks](localcell/contacts/README.md). Two touching sites each containing at least 4312 model contacts force a common orientation. A nonempty subset supporting these contacts within itself suffices for sharp density of the entire packing, with a sharp cost of thirty vacancies per replacement.

**[A simultaneous assignment of volume sixteen after two shells](localcell/together/together.pdf)** · [Proof guide and verification](localcell/together/README.md). Mark sites containing both inner shells of Barnes–Wall, in any orientation at each site. Their original lattice cells have disjoint interiors and avoid all other open unit balls. This needs no agreement outside the given shells.

**[The sharp insertion radius after two shells](localcell/insert/insert.pdf)** · [Rational identities and two checks](localcell/insert/README.md). Every further center is at distance at least $1+\sqrt3$, with exactly 61,440 possible positions at equality. The original lattice cell remains available to the center without entering any other open unit ball.

**[A Voronoi cell smaller than sixteen](localcell/localcell.pdf)** · [Coordinates and checks](localcell/README.md) · [Reading Li's four-dimensional proof](LI.md). Adding 61,440 sites to the two innermost Barnes–Wall shells gives a periodic example and a necessary ratio for weighted neighbor counts.

**[What the fixed-radius gap covers](uniqueness/ranges/ranges.pdf)** · [Applications](uniqueness/ranges/README.md) · [Centers and two sets of midpoints](uniqueness/midpoints/README.md). This includes both the truncated three-point theorem and our unrestricted density criterion at every fixed cutoff.

**[A strict gap for scalar Fourier comparisons at every fixed radius](uniqueness/fixed.pdf)** · [Scope and proof guide](uniqueness/README.md). Even the exact local pair counts of Barnes–Wall leave a positive gap when the comparison drops the tail by sign. The proof also gives a formal positive Fourier extension with larger mass at zero.

**[An obstruction to sharpness of four-center tests](edge/barrier/barrier.pdf)** · [Equations, computations and replays](edge/README.md). Even with all harmonic degrees, the tested inequalities admit 1.347988 times a weighted reference count. A single rational array exceeds the reference for every nonzero choice of nonnegative weights on the first two shells.

**[An unrestricted bound of 0.022428351631302](flat/README.md)** · The weighted shared-neighbor count is at most 30 on both sides of a right angle. The [primary](flat/verify.log), [integer](flat/crosscheck.log) and radial checks passed. The volume bound at radius $\sqrt3$ is greater than 10.4925366418023 per center.

**[How often can two regular simplices share a facet?](simplex/simplex.pdf)** · [Proof and tests](simplex/README.md). The number of long edges with sixteen shared near contacts obeys an inequality involving only pairs and triangles, with explicit costs for exceptions.

**[An unrestricted bound of 0.022428418940864](overlap/README.md)** · Combining the cubic trace and the four-point correction. The primary proof, [separate integer check](overlap/crosscheck.log) and both radial checks passed. The volume bound at radius $\sqrt3$ is greater than 10.4925051518822 per center.

**[A bound of 129 near contacts when one endpoint is saturated and the nine bands hold](orbit/cap/caps.pdf)** · [Tests allowing exceptional pairs](orbit/cap/README.md). An inequality on pair and triangle counts excludes the statistics suggested by two numerical relaxations.

**[Thirty shared contacts near a right angle](orbit/orbit.pdf)** · [Bands, proof and checks](orbit/README.md). Two families of thirty at one vertex require a squared distance outside nine specified bands. The counting inequalities allow exceptions and small perturbations.

**[An unrestricted bound of 0.022428957171409](trace/README.md)** · [Weighted common-neighbor bound by a cubic trace](trace/criterion.md). The interval proof, [integer replay](trace/crosscheck.log) and both radial calculations passed. The finite volume bound is greater than 10.4922534912465 per center.

**[A factor of 1.032946 without period assumptions on the reciprocal grid](sparsegrid/five/five.pdf)** · [Source and checks](sparsegrid/five/README.md). With all sites through squared radius five, the occupied and vacant tests can use the same three-point probabilities. The restriction on locations of centers remains.

**[A factor of 1.047551 on the reciprocal grid](sparsegrid/contact/contact.pdf)** · [Source and checks](sparsegrid/contact/README.md). Identifying contact triangles with triples in the previous test reduces the gap on this grid by more than half. Arbitrary periods and nonperiodic choices are allowed.

**[A bound with no period assumption on the reciprocal grid](sparsegrid/mean/mean.pdf)** · [Source and checks](sparsegrid/mean/README.md). Arbitrary subsets of $G=L^*$ have at most 1.109107 times the Barnes–Wall density at separation two. This goes below the exact scalar Fourier barrier of $623/548$.

**[A partnership test beats the scalar Fourier limit](sparsegrid/partners/partner.pdf)** · [Source and checks](sparsegrid/partners/README.md). For 2025 choices of periods the new integer bound is 526,196 sites, down from 529,047. The construction has 524,288.

**[A classification for intermediate periods](sparsegrid/periods/periods.pdf)** · [Source and checks](sparsegrid/periods/README.md). For 133,523 choices of periods between $4G$ and $2L$ the sharp number density on $G=L^*$ is $1/16$. Equality forces the periods $2L$. For the other choices the two-point linear program provably falls short.

**[A sharp mixed-shell bound under a coset condition](sparsegrid/mixed/mixed.pdf)** · [Source and checks](sparsegrid/mixed/README.md). Around a grid site the natural weighted count can reach 528. This is sharp with all outer points in one Barnes–Wall coset. At least 30 inner points force weight at most 512 regardless of cosets.

**[The second shell of Barnes–Wall has packing capacity 512](sparsegrid/star/star.pdf)** · [Source and two checks](sparsegrid/star/README.md). Among all 61,440 points of squared length six in Barnes–Wall of minimum length two, at most 512 can have pairwise distances at least $\sqrt8$. An example attains 512. The proof marks the antipodal pairs and imposes no closure on the selected set.

**[Sharp density on a reciprocal grid with doubled Barnes–Wall periods](sparsegrid/torus.pdf)** · [Source and checks](sparsegrid/README.md). Arbitrary occupation of 16,777,216 potential sites gives at most 65,536 centers. A signed inequality controls the squared distances of odd parity. Small simultaneous deformations of the sites and periods are also allowed.

**[Removing exceptional squared distances](removal/removal.pdf)** · [Guide](removal/README.md). Deleting $O(\sqrt M)$ sites clears $M$ residue violations with any fixed margin. In 16D any fixed positive density excess would force a positive fraction of **all** pairs into the exceptional intervals, even at distances comparable to the sample radius in every prescribed cone of positive opening angle.

**[Sharp density from tests on distant pairs](distant/distant.pdf)** · [Guide and dependencies](distant/README.md). Given **any** open displacement region containing arbitrarily large balls, checking suitable squared-distance exclusions on a bounded part suffices. One may use widely separated balls on a ray and leave every short distance unrestricted beyond separation. The size of the test is existential.

**[Two translates through distance 0.24891](center/axis/README.md)** · [Proof criterion](center/axis/criterion.md). Thirty-two rational inputs extend the earlier bound of 0.116 for $\operatorname{dist}(2t,L)$, with equality only on Barnes–Wall. A gap to the large-distance case remains.

**[A sharp 40-word mixed slice](slice/forty.pdf)** · [Source and checks](slice/README.md). With all squared grid lengths divisible by four the maximum is 40, dropping to 32 for prescribed complementary pairs. One slice can exceed the target mean by a quarter even in the divisible case.

**[An unrestricted bound of 0.022431126838456](varying/README.md)** · [Edge-dependent widths](varying/criterion.md). The interval proof and two radial implementations have passed. The [separate fixed-point replay](varying/crosscheck.log) also passed. The finite volume bound is greater than 10.4912405805197 per point.

**[Finitely many densities under a prescribed spectral exclusion](uniform/uniform.pdf)** · [Guide, example and checks](uniform/README.md). In every dimension with fixed separation and missing arc, only finitely many grid shapes and scales are needed. For rational input the exact attainable densities are decidable in principle.

**[An unrestricted bound of 0.022439885553812](rank/README.md)** · [Weighted affine dependence inequality](rank/criterion.md). The interval proof and two radial implementations have passed. The [separate fixed-point replay](rank/crosscheck.log) also passed. The finite volume bound is now greater than 10.4871431016428 per point.

**[A single missing arc at infinity](gap/gap.pdf)** · [Guide, source and arithmetic](gap/README.md). In every dimension, if the limiting squared frequencies fail to fill the circle modulo two, a separated set is a finite disjoint union of rational lattice translates. In 16D a suitable **finite** block of spectral exclusions suffices for sharp density, starting at **any** prescribed index. No explicit length is known.

**[Unrestricted upper density of 0.022442370495276](diamond/verification.md)** · Both arithmetic implementations and both radial comparisons passed. [Four-point inequality](diamond/README.md). An alternative radial choice gives a finite disjoint allocation of volume greater than 10.4859873350642 in radius $\sqrt3$ about each center. Independent review remains desirable.

**[Alternating spectral intervals](intervals/intervals.pdf)** · [Source and exact tests](intervals/README.md). Distributional spectral support at squared frequencies in $[0,1],[2,3],\ldots$ forces periodicity at every density, including possible sparse defects. The sharp upper bound follows with only finitely many of the excluded intervals, each shortened at both ends. This extends the visible frequency and aperture results.

**[From spectral shells to periodic packings](chirp/chirp.pdf)** · [Source and guide](chirp/README.md). Squared frequencies tending to the integers at infinity imply exact periodicity in dimension sixteen. Interpolation of squared Fresnel transforms gives a more general statement for translation bounded measures in every dimension.

**[A bound on relative displacements with arbitrary vacancies](roots/roots.pdf)** · [Source and checks](roots/README.md). A small explicit bound on relative motion along root steps suffices. Actual displacements need not be bounded, even modulo affine maps. The proof allows arbitrary holes and nonperiodic placements.

**[Vacancies in a strained lattice](holes/holes.pdf)** · [Source and checks](holes/README.md). Allow independent errors up to $W$ about a single affine image of either even unimodular lattice. Singular values within $t$ of one and $\sqrt2\,t+W\le1/50$ suffice. No occupation pattern is prescribed.

**[A grid with four steps per period](quarter/quarter.pdf)** · [Source and two checks](quarter/README.md). In the periodic grid of step $1/\sqrt2$ a count at squared distance five can pay for three exceptional types at squared distance seven. Also covers continuous perturbations under the stated conditions.

**[A discrete Korn inequality for the candidates](korn/korn.pdf)** · [Source and checks](korn/README.md). Deforming every original contact vector by less than $1/8$ after aligning a period deformation precludes a density increase, and equality requires a rigid motion. A bound of $1/10$ on the vector changes suffices for arbitrary placements without periods, with mean-square rigidity at equality.

**[A local density bound from a finite spectral exclusion](aperture/aperture.pdf)** · [Source](aperture/aperture.tex) · [Short version with boundary error](neargrid/neargrid.pdf) · [Source](neargrid/neargrid.tex). It suffices to keep the spectrum near integer squared lengths through a finite radius. Errors on both sides are allowed. At equality with the origin isolated in the spectrum, this forces a periodic equality pattern everywhere.

**[Periodic models for integer spectral support](shells/shells.pdf)** · [Source](shells/shells.tex). Even for distributional support, the number density is a multiple of $1/8192$. At any fixed accuracy and viewing radius, the volume of neighborhoods in a radius $R$ ball failing to match a periodic model of the same density is $O(R^{14})$. The [later proof](chirp/chirp.pdf) eliminates these exceptions entirely.

**[Sharp bound under a spectral condition](visible/visible.pdf)** · [Source](visible/visible.tex). Vanishing Fourier coefficients at squared frequencies in a finite initial list of intervals $(1,2),(3,4),\ldots$ suffice, by using the earlier stability theorem. For the full list the proof is independent and forces exact integrality and identical shell counts at every center. This condition permits cancellations between translates.

**[Reciprocal integrality](dual/dual.pdf)** · [Source](dual/dual.tex). An embedding theorem for even lattices in rank sixteen and a description of all packings for which the entire reciprocal lattice has integral squared lengths. A check below squared length 12.5 suffices.

**[Two Fourier tests obtained by lifting to dimension 24](lift/lift.pdf)** · [Source](lift/lift.tex). Averaging the tests allows nonlattice examples. A sparse simplex defeats a universal splitting. The scalar sufficient condition also fails arbitrarily close to optimal examples by a directional compression.

**[Earlier unrestricted upper density of 0.022454232096732](share/README.md)** · Two full local checks and two radial comparisons. A second radial replacement gives a finite disjoint allocation of more than 10.4804543849323 within radius $\sqrt3$. The target volume is 16.

**[A sharp bound under the 11.75 condition](directed/directed.pdf)** · [Source and checks](directed/README.md). With separation two, assume squared distances strictly below 11.75 between distinct centers are in $\{4,6,8,10\}$. This suffices for the sharp density bound, even with a small positive tolerance. Applicability to non-lattice packings depends only on the distance rule.

**[Two populations in an opposite cap](disk/disk.pdf)** · [Source and two checks](disk/README.md). Under the 11.40 condition, fourteen partners with products in $[-2.95,-2.90]$ limit the number with products in $[-1.90,-1.875]$ to 230. A numerical test shows the limitation for averages.

**[A counterexample in a contact projection](link15/README.md)** · **[Excluding the extension](link15/patterns.pdf)** · [Opposite-pair version](link15/covering.pdf). A proposed bound of 204 lines fails with 220 lines. A new compatibility argument shows that these examples cannot occur inside a contact set larger than 3884 under a squared-distance rule below 11.40. The test can use as few as 88 projected points.

**[Simultaneous large opposite caps](cluster/cluster.pdf)** · [Source and checks](cluster/README.md). In a single contact set under the distance rule below squared distance 11.58, at most sixteen directions can attain the maximal sum of opposite products with a group of nine to sixteen partners. At most eighteen can do so within $10^{-10}$. This is a geometric restriction on contact sets.

**[Projected partners and the cutoff 11.80](cone/cone.pdf)** · [Source and checks](cone/README.md) · [Endpoint estimate](marks/marks.pdf). The sharp density bound holds when all squared distances below 11.80 between distinct centers are restricted to 4, 6, 8 and 10, with separation two and even a small positive tolerance. The single contact theorem reaches 11.75.

**[Sharp local volume with arbitrary vacancies](vacancy/vacancy.pdf)** · [Source and checks](vacancy/README.md). It suffices that every nearby center be close to a site of a copy of $D_{16}^+$ or $E_8\oplus E_8$. No occupancy pattern is prescribed and the copy may vary with the center. Each selected site receives volume 16 inside radius $\sqrt3$, plus a gain for missing or stretched contacts. The test radius and tolerance are existential.

**[Sharp local volume for perturbed contact configurations](strain/strain.pdf)** · [Source and checks](strain/README.md). In arbitrary packings, assign volume 16 within radius $\sqrt3$ to each center locally close to a full reference through radius seven, allowing both lattice and non-lattice references. The extra volume for increased contact lengths has the best possible linear coefficient. The permitted perturbation is existential.

**[Three incompatible simplices in one Delaunay cell](starcell/starcell.pdf)** · [Source and checks](starcell/README.md). A single non-lattice example now rules out the simplex and counting strategy with corrections of **all** face dimensions. This strengthens the earlier obstruction and gives a positive separation from sharpness for that particular method.

**[A quadratic taper and radial optimization](taper/README.md)** · The unrestricted upper density bound improves to **0.022454729624861**. The simultaneous volume allocation in radius $\sqrt3$ improves to more than **10.4802196010269** per site. Both checks pass for each result.

**[An obstruction to sharp simplex inequalities](cells/cells.pdf)** · [Source and checks](cells/README.md). Two examples of the proposed density and a prism rule out a direct extension of a local strategy from dimension four. The proof covers nonnegative face corrections involving up to fourteen sites, and a signed variant for edge weights.

**[Updated unrestricted bound and finite volume](radial/README.md)** · The density of arbitrary packings is at most **0.022455112759**. Simultaneous disjoint allocation in radius $\sqrt3$ improves to more than **10.4800422696859** units per center. The new radial coefficients use the local inequalities from the earlier work.

**[Finite volume at radius $\sqrt3$](volume/volume.pdf)** · [Source and checks](volume/README.md). Every center can simultaneously receive a disjoint region of volume 10.4800094644878 within this radius. Larger matching neighborhoods allow the sharp weight 16. The resulting unrestricted upper density bound is the same as the starting one.

The question is whether every set of centers in $\mathbb R^{16}$ with mutual distances at least two has upper number density at most $1/16$. For unit balls this would give occupied fraction $\pi^8/(16\cdot8!)$. The earlier [lattice draft](../solo16/single/single.pdf) uses closure under addition. For arbitrary packings the starting upper bound is [0.022455192541221](../solo16/universal/README.md).

## Initial priorities

1. **Finite volume.** The [local theorem](../solo16/stars/stars.pdf) gives a region of volume 16 within distance $\sqrt3$ at every center agreeing through $\sqrt{12}$ with one of the proposed optima. Every other center retains a unit ball and a distant group of centers can obtain an average $256\pi^8/(9\cdot8!)$ by Blichfeldt. Improve that allocation. First test the global Fourier certificate against volume measure on a union of expanded balls, changing the Fourier multiplier to shrink the support needed in space. Check that the three-point and four-point terms still apply to a finite set. Test how far a deficit can be localized to the centers missing the perfect neighborhood.
2. **Eliminating configurations.** The [three short distances and extra angle test](../solo16/annulus/partners/partners.pdf) leave an exceptional interval of contact products. Can 4320 contacts really coexist with such a pair? For an edge from zero to $v$ inspect common neighbors $z$ with $v-z$ also a neighbor. If $-2<x\cdot v<-1$ on another contact, the two products with $z,v-z$ have just three choices up to exchange. Use the resulting heights, the lattice generated by many integral products, and restrictions on the geometry of the common neighbors. Keep track of assumptions that would prevent a statement about arbitrary packings.
3. **Midpoints and Fourier positivity.** A lattice counts opposite edges in classes modulo two. In an arbitrary packing use actual midpoints as extra marked points, with separation depending on edge lengths. Test matrix Fourier inequalities on the center and midpoint distributions. Include the distinction between edges sharing an endpoint and disjoint edges. Compare with the [existing inequalities](../solo16/universal/criterion.md) before committing to a large verification.
4. **Translates and stability.** Try to close the two-translate case by studying how far a shift can move away from a half-period without forcing lower density. This would give a restricted theorem. Use it to test ideas for arbitrary periodic packings.

The priorities can change with evidence. Proofs should include reproducible checks and distinguish sampled searches from bounds. External references for the local approach include [the Kepler proof](https://arxiv.org/abs/1501.02155) and the recent dimension-four manuscripts by [Jaswal](https://manvirjaswal.github.io/papers/sphere-packing-dimension-4/) and [Li](https://hexagonmath.org/pdf/2612.02146v1). See also [Cohn, de Laat and Salmon](https://arxiv.org/abs/2206.15373) on three-point bounds and [Cohn and Triantafillou](https://arxiv.org/abs/1909.04772) for a limitation of the two-point linear program. I have not independently verified these works.

See the [center and midpoint criterion](midpoint/criterion.md) for the matrix inequality and the [two-translate notes](center/README.md) for the labeled-lattice experiment.
