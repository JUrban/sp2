# Open questions and priorities

[Research notebook](NOTEBOOK.md) · [Results and verification](README.md)

Last review at 09:54 UTC, December 28. The primary goal remains the general bound, including periodic packings with arbitrarily many sites. The order here reflects potential progress on that goal. The numerical work runs alongside the proof attempts.

## Current focus · How can we detect the hypothesis we need?

**Near-term work.** The numerical unrestricted test puts substantial weight on nearly right triangles. The [trace bound](trace/criterion.md) restricts the common neighbors. A pair with 30 shared contacts near the threshold forces a whole cross-polytope to high accuracy. The [contact shell bound](orbit/cap/README.md) now relates this count to the pattern of distances in a star. Measure the effect on the optimization. At the next concentration, squared separation 17/8 in minimum-one units, the corresponding figure is a regular simplex. The [new arithmetic tests](simplex/scalar.py) preclude an extra contact touching two vertices with all distances in the frequent ranges. The [mean inequality](simplex/README.md) does give a contradiction on all three sets of concentrated statistics so far. Test sensitivity to broadening the support. Focus more on what a proof approaching the sharp bound needs.

**Restrictions on possible configurations.** The [removal proof](removal/README.md) shows that the violating pairs must have positive density among all pairs and a fixed excess forces many violations at macroscopic distance even in narrow cones. Can the reciprocal grid $G=L^*$ support a denser packing without a prescribed period? The [first proof](sparsegrid/README.md) works for $2L$ periods. The [two-point barrier](sparsegrid/four/README.md) for period $4G$ is exact. The [outer shell theorem](sparsegrid/star/README.md) now gives a complete answer to one half of a local test. The [two-shell proof](sparsegrid/mixed/README.md) shows that the weight can reach 528 instead of the desired 512. There is now a [bound with no period assumption](sparsegrid/mean/README.md) within 10.91% of Barnes–Wall. Testing the contact statistics gave a [verified improvement to within 4.756%](sparsegrid/contact/README.md). The [four-shell bound](sparsegrid/five/README.md) is within 3.295%. The numerical return from adding conditional counts is diminishing. For the [intermediate period classification](sparsegrid/periods/README.md) the first case beyond the reach of the two-point bound, type 3a, now has an improved [partner bound](sparsegrid/partners/README.md). If pursuing the finite approach, look for a more decisive obstruction in the fibers before optimizing further.

The [relative displacement theorem](roots/roots.pdf) needs labels, and the [perturbation theorem](korn/korn.pdf) needs a correspondence with the contacts of a model. The [four-step grid](quarter/quarter.pdf) needs fewer labels but still a discretization. In the next stage return to arbitrary center measures. Keep track of which statements require the statistics of actual point configurations. Two-point positivity alone has a known gap. Test new inequalities first on the extremal examples, sparse finite configurations and the numerical optimizers of weaker bounds.

**Fourier project.** The [gap theorem](gap/gap.pdf) answers the latest question. The [uniformity theorem](uniform/uniform.pdf) now gives a bounded list and an exact decision procedure. Return to paying for energy in the remaining intervals. One idea is to interpolate between physical and Fourier exclusions using a combination of the two modular kernels. Check the rates of decay before using any asymptotic sign condition.

**Geometry project.** Try to lower the cost of the missing labeling step by recovering coordinates from contact patterns or by an inequality that does not require the labels. For arbitrary packings also seek an improvement to the four-point bound by detecting unrealizable stars. A different direction is an isolated result for an unrestricted number of translates of some family of period lattices.

**Grid project.** The [sharp result of 40 under divisibility](slice/forty.pdf) blocks a proposed proof by slicing even for a very restricted distance set. Can the short triples in the full grid pay for the defect in the [finite Fourier bound](quarter/quarter.pdf)? Start with even parity and no pairs at squared grid distance ten. Watch whether excluding these severely affects the relaxation. If the effect is tiny, a larger semidefinite program of the same kind may have low priority.

### What power can we get from the signed Fourier identity?

**Resolved at 03:00.** Exclusion of only finitely many compact subintervals strictly inside $(1,2),(3,4),\ldots$ does suffice for the sharp upper density bound. For the full alternating intervals, the distributional support condition even forces periodicity. The [earlier possible exceptions of volume $O(R^{14})$](shells/shells.pdf) are impossible. The new argument recovers sparse defects one at a time by their quadratic phase correlations. See the [proof audit](intervals/README.md).

**Why this matters.** Reducing the forbidden region makes the remaining general problem more focused. Ultimately the objective is to pay for genuine energy in the forbidden bands by a density loss, or to change methods. The sharp upper bound remains unproved for arbitrary packings. The latest [unrestricted computation](flat/README.md) gives 0.022428351631302. The [24-dimensional lift](lift/lift.pdf) is a useful diagnostic. Sections 9 and 10 disprove two scalar reductions by a perturbation with 2160 fixed contacts.

## 1. Which ambient geometric hypotheses can be eliminated?

**Solved part.** The [vacancy paper](vacancy/vacancy.pdf) handles an arbitrary subset of sites in an ambient lattice, with small perturbations and even different lattices in different neighborhoods. Missing sites are harmless if the occupied sites fit the ambient coordinates. The [strain proof](strain/strain.pdf) has a much smaller test radius for neighborhoods matching a full configuration.

**Additional progress.** [Arbitrary vacancies under strain](holes/holes.pdf) and [local displacement differences](roots/roots.pdf) now give explicit bounds with common global labels. The latter tolerates unbounded deviations from every affine map.

**Next tests.** Can the local volume inequality be obtained from prescribed short distances alone, or with a substantially shorter test radius? Local integral Gram matrices need not have an embedding in a unimodular lattice. For a different method, the Fourier multiplier in the [unrestricted finite volume argument](volume/volume.pdf) cannot simply be made sharp. At a deepest hole of a full reference the periodization of a continuous auxiliary function nonpositive outside the covering radius is nonpositive. If its integral were positive and all nonconstant Fourier components of the periodization vanished at equality, this would be impossible. A discontinuous allocation or terms involving neighborhoods seem worth trying.

**Review.** In the new proof check the probability bound, treatment of an empty root component, the passage from periodic triangles to finite neighborhoods, and the use of reference Voronoi cells in the stress calculation. A simpler proof or a quantitative radius would help later applications.

## 2. Can density force the local tests?

**Progress.** [The projected partners paper](cone/cone.pdf) reaches 11.75 for one contact set and the [directed comparison](directed/directed.pdf) now reaches the same cutoff for sharp density under a global condition. Prove a density result using only the local restriction at high-contact sites or with a shorter forbidden interval. Higher priority goes to a qualitative reduction in the distance conditions than to optimizing the last decimal.

**Starting point.** The [partners theorem](../solo16/annulus/partners/partners.pdf) reduces one version of the problem to pair distances below 10 and tests only on large contact sets. The contact vectors have squared length four. In the gap problem their pairwise products can be in $[-4,-1]\cup\{0,1,2\}$. An unpaired vector can have nonintegral products only on the negative side. Exact antipodal pairs see integral products everywhere. The obstacle nearest to the known result is $-2<u\cdot v<-1$.

**New obstruction.** The [projected-line counterexample](link15/README.md) rules out a universal bound of 204. The [exclusion paper](link15/patterns.pdf) rules out extensions of this family to more than 3884 contacts under the rule below 11.40. Seek universal information on the possible links of a large contact set.

**Test next.** The [simultaneous cap bound](cluster/README.md) controls very precise extremes. Can it be turned into a constraint on distributions of angles that occur in the [numerical experiment](link/README.md)? For a unit direction $e$, the cap $e\cdot u>\sqrt{3/2}$ consists of vectors with mutually nonnegative integral products. Two such vectors have product strictly above $-1$. In a set of 4320 directions, the mean size of this cap under random $e$ is about 19.38 by spherical integration. Test whether many cap spans are redundant enough to force integral structure in adjoining caps. An average above 16 alone does not imply full rank. Also test the geometry of the common neighbors of a bad pair and sums of opposite projected contacts. Read the [earlier numerical barriers](../solo16/four/README.md) before repeating a relaxation.

**What would count as progress.** A verified extension below squared cutoff 11.75, a bound on total exceptional cost strong enough for the [weighted criterion](../solo16/annulus/weighted/README.md), or a structural classification of large contact configurations with these products. The central objective would then be to remove the remaining short-distance hypotheses.

## 3. What geometric information is absent from the unrestricted relaxation?

**Starting point.** [The current criterion](../solo16/universal/criterion.md) keeps positive angular sums on whole stars and bounds positive payments for long edges by common-neighbor counts. The radial reoptimization is cheap once the local data pass. The largest numerical gap is geometric. The hypotheses do not enforce that independently extremal projected stars coexist.

**Progress at 04:18.** The [affine dependence estimate](rank/criterion.md) uses all the dependencies in a projected group of points. It yields an [improved bound](rank/README.md). The variable width [linear taper](varying/criterion.md) has now passed both local implementations and two radial implementations. The next step is to identify constraints separating the new approximate optimizer, in particular on simultaneous angular and radial statistics about pairs of points.

**Other tests.** Compare an optimized sampled dual solution with necessary properties of a realizable point pattern. An extra inequality is most promising when it demonstrably separates that dual solution. Try radial and angular dependence in projected kernels, then statistics of oriented edges. Require a favorable result after optimizing on the new sampled constraints and searching for violations away from the sample. Perform the expensive arithmetic certification after those tests.

**What could fail.** Residuals near a sampled optimum can overwhelm a tiny improvement. A price computed against a single approximate dual solution is a diagnostic only. The [midpoint experiments](midpoint/README.md) are an example of this issue. A large gap to sharpness after increasing polynomial degree calls for new constraints.

## 4. Can the two-translate case be closed?

For $L\cup(t+L)$ the outstanding interval in $\operatorname{dist}(2t,L)^2/4$ is $(0.01535,0.80865)$. Read the [centering experiment](center/README.md), [lower endpoint](center/axis/README.md) and [upper endpoint](../solo16/translates/allowance/README.md). The odd vectors close to the minimum lie in a thin strip, the even and odd populations have separate capacities, and differences of nearby odd vectors are even. A useful next test would couple these three facts. This case is a test of methods for periodic packings and does not settle general optimality.

## Proof review

Revisit the new local volume argument independently, particularly the one-sided inclusion of determining patches, covariance under relabeling, the two integrations by parts, and disjointness of the reserve from all transferred weights. Check the dependencies in the earlier contact-star argument as needed. For any new unrestricted bound, record the exact input digest, exact quotient, two arithmetic logs, numerical fit and any changes of checker range. Keep a negative result with its precise hypotheses so a later attempt can test whether it escapes the obstruction.
