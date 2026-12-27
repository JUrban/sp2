# Open questions and priorities

[Research notebook](NOTEBOOK.md) · [Results and verification](README.md)

Last review at 21:07 UTC, December 27. The primary goal remains the general bound, including periodic packings with arbitrarily many sites. The order here reflects potential progress on that goal. The numerical work runs alongside the proof attempts.

## 1. Can the sharp local argument tolerate missing or abnormal sites?

**Starting point.** [The strain proof](strain/strain.pdf) controls a full neighborhood, including perturbations. For any finite family of marked sites in a packing $Y$ it pays a strictly positive amount per contact-boundary site from volume inside the marked union and outside all other unit balls. Its first-order gain is optimal.

**Test next.** Let the matching be one-sided in the other direction. Each actual nearby center should be close to a reference site, with some reference sites vacant. For a finite set of actual centers, one can cut off interpolation near missing labels. The errors at the cutoff should be small relative to the nominal volume lost through the vacancies. Check first whether this works using one globally fixed reference with arbitrary holes, then examine charts that need only agree where they overlap densely. An equality or rigidity statement requires separate attention to holes of zero density.

**What could fail.** Where there are large holes the choice of reference need not be unique. Two assignments from different charts can overlap even with no displacement. The proof must pay for that overlap or prove compatibility from the occupied sites alone. A proof for small perturbations of a global subset only would still be a restricted theorem.

## 2. Can density force the local tests?

**Starting point.** The [partners theorem](../solo16/annulus/partners/partners.pdf) reduces one version of the problem to pair distances below 10 and tests only on large contact sets. The contact vectors have squared length four. In the gap problem their pairwise products can be in $[-4,-1]\cup\{0,1,2\}$. An unpaired vector can have nonintegral products only on the negative side. Exact antipodal pairs see integral products everywhere. The obstacle nearest to the known result is $-2<u\cdot v<-1$.

**Test next.** For a unit direction $e$, the cap $e\cdot u>\sqrt{3/2}$ consists of vectors with mutually nonnegative integral products. Two such vectors have product strictly above $-1$. In a set of 4320 directions, the mean size of this cap under random $e$ is about 19.38 by spherical integration. Test whether many cap spans are redundant enough to force integral structure in adjoining caps. An average above 16 alone does not imply full rank. Also test the geometry of the common neighbors of a bad pair and sums of opposite projected contacts. Read the [earlier numerical barriers](../solo16/four/README.md) before repeating a relaxation.

**What would count as progress.** A verified extension below squared cutoff 11.86, a bound on total exceptional cost strong enough for the [weighted criterion](../solo16/annulus/weighted/README.md), or a structural classification of large contact configurations with these products. The central objective would then be to remove the remaining short-distance hypotheses.

## 3. What geometric information is absent from the unrestricted relaxation?

**Starting point.** [The current criterion](../solo16/universal/criterion.md) keeps positive angular sums on whole stars and bounds positive payments for long edges by common-neighbor counts. The radial reoptimization is cheap once the local data pass. The largest numerical gap is geometric. The hypotheses do not enforce that independently extremal projected stars coexist.

**Test next.** Compare an optimized sampled dual solution with necessary properties of a realizable point pattern. An extra inequality is most promising when it demonstrably separates that dual solution. Try radial and angular dependence in projected kernels, then statistics of oriented edges. Require a favorable result after optimizing on the new sampled constraints and searching for violations away from the sample. Perform the expensive arithmetic certification after those tests.

**What could fail.** Residuals near a sampled optimum can overwhelm a tiny improvement. A price computed against a single approximate dual solution is a diagnostic only. The [midpoint experiments](midpoint/README.md) are an example of this issue. A large gap to sharpness after increasing polynomial degree calls for new constraints.

## 4. Can the two-translate case be closed?

For $L\cup(t+L)$ the outstanding interval in $\operatorname{dist}(2t,L)^2/4$ is $(0.003364,0.80865)$. Read the [centering experiment](center/README.md), [lower endpoint](../solo16/sparse/README.md) and [upper endpoint](../solo16/translates/allowance/README.md). The odd vectors close to the minimum lie in a thin strip, the even and odd populations have separate capacities, and differences of nearby odd vectors are even. A useful next test would couple these three facts. This case is a test of methods for periodic packings and does not settle general optimality.

## Proof review

Revisit the new local volume argument independently, particularly the one-sided inclusion of determining patches, covariance under relabeling, the two integrations by parts, and disjointness of the reserve from all transferred weights. Check the dependencies in the earlier contact-star argument as needed. For any new unrestricted bound, record the exact input digest, exact quotient, two arithmetic logs, numerical fit and any changes of checker range. Keep a negative result with its precise hypotheses so a later attempt can test whether it escapes the obstruction.
