# A local identity near the full equality references

This lemma is for use in [the tolerance argument](tolerance.md). Let $\mathcal F$ contain one representative of each isometry class in the [finite reference list](equality.md). Write $V=16$. Fix a smooth radial probability bump $\eta$ supported within radius one. For a packing $Y$ write $\mu_Y$ for counting measure and
\[
 f_Y=1-V\eta*\mu_Y .
\]

**Local identity.** On regions whose sufficiently large neighborhoods match full reference patches to sufficiently small positional error, there is a bounded, smooth vector field $F_Y$, given by a fixed finite-range rule, such that
\[
 f_Y=a_Y+\operatorname{div} F_Y,\qquad a_Y\ge0.               \tag{1}
\]
The rule respects Euclidean isometries. As the positions tend to an exact reference on the required neighborhoods, $F_Y$ and its first derivatives converge uniformly on compact interior sets to those of the reference. For each exact reference $X$, $a_X=0$ and $F_X$ is periodic of mean zero. On a periodic configuration where the rule applies everywhere, equality of the density with $1/V$ forces the configuration to be a reference up to isometry.

Here and below full matching means two-sided correspondence including all model positions on the relevant interior neighborhoods, with a fixed extra margin at the boundary. All site-centered radii in the rule can be chosen to avoid the discrete reference distances. The statement only uses regions with full matching. Separate estimates in the tolerance argument cover arbitrary defects.

## 1. Local recognition and first variations

We detail the use of [the local volume method](../../sprint/a10/local.md), especially the difference between summed and pointwise control. Each reference satisfies the two framework hypotheses by [perfect rigidity](perfect-rigidity.md). Thus §§1–3 of that method give the following tools.

* Every finite row on displacements that vanishes on infinitesimal isometries is a finite linear combination of derivatives $D_{ij}$ of squared contact lengths. Indeed every infinitesimal field preserving the contacts is a rigid motion, even without growth conditions, by the Laurent polynomial argument in §1. Apply algebraic separation in the vector space of finite rows.
* Any periodic collection of such rows whose sum over a period vanishes on affine-plus-periodic displacements is a divergence of periodic antisymmetric transfers, each a finite linear combination of contact rows. For the proof, move the rows to one site in the period cell, then write their sum as a finite combination of $D_{ij}$ applied to period differences, as in §2. Constant site values of sum zero can likewise be transferred.
* On full matches of sufficiently large patches, labels on overlaps are intrinsic up to symmetries. To see the version for our finite list, two exact reference copies coinciding on a sufficiently large ball coincide everywhere. Otherwise take a sequence of expanding matching balls, anchor a common site and choose its two types from fixed finite lists. A fixed affine basis near it has finitely many possible images. Passing to a subsequence fixes the isometry and forces agreement everywhere. For shrinking errors on fixed sufficiently large overlaps, compactness gives an exact limiting match and hence a global symmetry. The label assignments on any smaller fixed interior agree exactly after this symmetry by separation. In particular inequivalent references cannot both label such an overlap. One only needs this for finitely many fixed comparison radii, all chosen before the tolerance.

Average the finite rules over the reference symmetry group modulo periods, as in §2 of the local volume method. This gives invariant rows, transfers and weights. If a symmetrized periodic rule is needed, average over cosets $gP$ of the periodic translation subgroup. The subgroup has finite index and the pushforward rule is independent of the representative, so the resulting rule is invariant.

Choose a nonnegative smooth radial cutoff $\phi$ on a sufficiently large ball, positive throughout the interior, such that the translates by each reference cover with a strict margin. Near full interiors let
\[
 w_p(x)=\frac{\phi(x-p)}{\sum_{q\in Y}\phi(x-q)},\qquad U_p=\int w_p .
\]
Each $U_p$ is a smooth isometry-invariant function of the finitely many relevant positions. At a reference the sum over representatives is the period volume. There are invariant antisymmetric finite-range constant transfers $b^0_{pq}$ making $U_p+\sum_q b^0_{pq}=V$ there. The derivative of the sum of raw volumes on affine-plus-periodic displacements with linear part $A$ is the period volume times $\operatorname{tr} A$, by differentiating the perturbed period volume. The positive stress and the second tool above give finite-range antisymmetric transfers of contact rows making the adjusted derivative at each site a strictly positive combination of incident contact derivatives. This is formula (5) of [§5](../../sprint/a10/local.md#5-the-first-variation).

Evaluate these linear combinations of rows on actual **squared openings** $|p-q|^2-4$, and call the transfers $b^1_{pq}$. These openings are nonnegative on the model contacts. Set $S_p$ equal to the sum of the openings of model contacts incident to $p$. Let $e_p$ be the least maximum positional error of a centered isometry fitting a fixed full patch about $p$ of radius $J$ containing all the relevant points and supports. The value is independent of the chart by recognition. Taylor expansion in a best fitting frame gives uniform $\lambda,C>0$ with
\[
 U_p+\sum_q(b^0_{pq}+b^1_{pq})-V\ \ge\ \lambda S_p-Ce_p^2.           \tag{2}
\]
Only full interiors are being used, so no cutoff on transfers is needed here.

There is also a fixed radius $J'$ and constant $C'>0$ such that
\[
 e_p\le C'\sum_{|q-p|\le J'}(S_q+e_q^2).                           \tag{3}
\]
This is (8) of [§6](../../sprint/a10/local.md#6-interior-estimates-and-summation). For clarity, express every squared distance derivative in the $J$-patch by finitely many contact rows. Join their sites by fixed contact paths and fit in the frame about $p$. Along a path, frames of successive sites differ on a shared affine basis by at most the sum of the two fitting errors. By affine interpolation the error at any site in the finite formula is thus $O(\sum e_q)$ on the paths. Taylor's formula then controls every squared distance change by the right side of (3). The maximum change controls the fitting error by taking the Gram matrix of a basis and its polar factor. Enlarge $J'$ to contain the paths. All neighborhoods in these estimates are fixed, and the constants are uniform on the finite list.

## 2. Turning (2) into pointwise nonnegativity

Fix a small $\tau>0$ and only use full neighborhoods on which $e_q\le\tau$. Include $q=p$ in the sums with radius $J'$ and let their cardinalities be at most $N$. Choose $A>2CC'$ and add the antisymmetric transfers
\[
 b^2_{pq}=A\tau(S_q-S_p)+A\tau^2(e_q-e_p)\quad (|q-p|\le J'),
\]
zero for more distant pairs. Choose $\tau$ small enough that $\lambda-AN\tau\ge\lambda/2$ and $C+AN\tau\le2C$. Set $b=b^0+b^1+b^2$ and $A_p=U_p+\sum_q b_{pq}-V$. By (2) and $e_p^2\le\tau e_p$,
\[
 A_p\ge \tfrac{\lambda}{2} S_p
 + A\tau\sum_{|q-p|\le J'}(S_q+\tau e_q)-2C\tau e_p
 \ \ge\ \tfrac{\lambda}{2} S_p + (A/C'-2C)\tau e_p\ge0
\]
using (3). In particular zero surplus forces $e_p=0$. The fixed small $\tau$ is used in the rule even on a sequence whose actual errors tend to zero. This makes the rule independent of the sequence.

## 3. A vector field

For points $y,z$ let $J(y,z)$ be the vector measure along the oriented segment from $y$ to $z$, parametrized linearly on $[0,1]$ with vector weight $z-y$. Its divergence is $\delta_y-\delta_z$. Define on sufficiently deep interiors
\[
 F_Y=\eta*\left(
  \sum_p\int w_p(y)J(y,p)\,dy
   -\tfrac12\sum_{p,q} b_{pq}J(p,q)\right),\qquad
 a_Y=\eta*\sum_p A_p\delta_p .
\]
Use ordered pairs in the second sum. These formulas are local because the segments have bounded length. The divergence identity, $\sum w_p=1$ and antisymmetry give (1). The fields are uniformly bounded on the required full neighborhoods, and the convolutions and their spatial derivatives are continuous under convergence to a reference. This follows by the finite supports, invariant labels, continuous fitting errors and strict coverage margin. A model has $A_p=0$ everywhere. Its vector field is periodic and changes sign under inversion about an occupied site since the rule is isometry-equivariant. It therefore has mean zero.

When these formulas apply everywhere on a periodic packing, equality of density gives zero integrated surplus, hence $A_p=0$ and $e_p=0$ at every site. Full patches then agree exactly. By taking $J$ larger than the recognition radius plus several covering radii, these patches glue to one reference. For example any point is within a bounded distance of a site by full matching. Pass between patches along a segment by choosing nearby sites at bounded steps. Exact recognition forces their full reference copies to be identical.
