# Sphere packing in open dimensions

**Research report, 26 December 2026**

What fraction of Euclidean space can congruent balls occupy without overlapping? We bound $\Delta_n$, the supremum of the occupied fraction over all packings in $\mathbb R^n$. We also study when local structure forces a sharp answer. **No previously open unrestricted dimension is solved here.**

## Principal results

* **Every dimension.** With $\gamma=\tfrac12\log(2\pi/e)$ and natural logarithms, our [uniform bound](lead/continuation/README.md) gives $\log\Delta_n<-\gamma n+2.837n^{1/3}$ for every positive integer $n$. Two versions with negative logarithmic terms improve it in parts of the range.
* **Large dimensions.** The [contour argument](lead/adaptive/near.md) gives $\Delta_n<2^{-0.604402888 n}$ for $n\ge10^{18}$. A [disk estimate](a55/wide/disc/README.md) already beats the reference exponent $\gamma/\log 2=0.60440054429\ldots$ from dimension four billion.
* **Finite dimensions.** Each of the 4,090 upper bounds in the starting table is now strictly smaller. The [extended table](results.csv) gives 65,530 individual bounds from 5 through 65,536, omitting 8 and 24. A [compressed table](lead/continuation/coefficients.csv) covers the next 99,934,463 dimensions.
* **Sharp results under hypotheses.** The main geometric advances concern irregular sites in 5D–7D, parallel layers in 9D and 14D–23D, and a family of nonlinear constructions in 28D.

![Comparison of earlier and current density bounds](comparison.png)

Both vertical scales are logarithmic. Each comparison uses the [same earlier table](../results.csv) at commit 59c8f90. The break after 1,260 is a change in available proof methods. These gains measure improvements to upper bounds. They give no estimate of the distance to the true optimum.

**Status.** These are working proofs with computational certificates and internal checks. Several arguments use results from preprints. Independent mathematical review is needed. The comparisons do not establish priority.

<!-- page -->

# Bounds for arbitrary packings

## Small dimensions

The ratio column is rounded down to six places. The 8D and 24D optima were already known.

| $n$ | Strict upper bound on $\Delta_n$ | Earlier / current | Earlier bound |
|---:|---:|---:|---:|
| 5 | 0.504159633315426 | 1.000550 | 0.504437297706625 |
| 6 | 0.400173342585461 | 1.000415 | 0.400339769586546 |
| 7 | 0.316145076917318 | 1.000691 | 0.316363789524426 |
| 9 | 0.18761974898640 | 1.017315 | 0.19086844934556 |
| 10 | 0.13870888553164 | 1.030984 | 0.14300677094204 |
| 11 | 0.10355271998089 | 1.019772 | 0.10560022210202 |
| 12 | 0.076917641232861 | 1.020243 | 0.078474690698366 |
| 13 | 0.057352176301297 | 1.034442 | 0.059327535132989 |
| 14 | 0.042696740930665 | 1.046100 | 0.044665085646339 |
| 15 | 0.031660613446898 | 1.058589 | 0.033515601963893 |
| 16 | 0.023275950043737 | 1.066467 | 0.024823043113424 |

## Using the volume outside a crop

In 5D–7D take balls of radius one and enlarge them to radius $R$. If the enlarged union has volume at least $C$ per center and at least a fraction $p$ of space remains outside it, the original density is at most $(1-p)V_n/C$, where $V_n$ is unit-ball volume. This follows by counting centers in a periodic cell. Large boxes with a separating border give the same conclusion for arbitrary packings.

The [5D proof](a32/FINAL.md) and [6D proof](a44/d6/refined/README.md) improve the volume estimate by retaining terms from Li's local inequalities. A neighbor at a middle distance can constrain several closer neighbors. We mark up to four such neighbors in 5D, use polynomial estimates adapted to their distances and subtract repeated charges. In 5D the limiting case has 42 near neighbors and three marked neighbors. In 6D varying the weights on rank-one terms of the positive matrices helps the case of 79 near neighbors. The [exterior estimate](a19/README.md) uses the total dihedral angle around a face and the same volume counted at a Voronoi vertex.

In 7D the [localized tests](a45/d7/LOCALIZED.md) use Hesse's framework, [an exterior bound](a39/README.md) and an [independent count](a32/local.md). The [replay guide](REPRODUCE.md) identifies the external geometric and Fourier inputs.

## Neighbor counts and cyclic cancellation

From 9D through 48D we use weighted counts of nearby centers and positivity of spherical harmonic kernels. The [joint proof](a02/bv3/JOINT.md) in dimensions 9–12 permits some positive contributions to a local count. A second kernel compensates after summing over the same triangles. In [13D–16D](a19/bv3/README.md) and [17D–48D](a06/bv3/README.md) other weighted angular witnesses give the selected bounds.

<!-- page -->

# From individual witnesses to intervals

## Where the bounds come from

For each dimension the [merge](merge.py) selects the smallest available upper endpoint among eligible certificates. All comparisons use decimal arithmetic. The last column below compares the earlier table to the new one and rounds down. Dashes indicate extensions beyond that table.

| Dimension | Strict upper bound, rounded up | Factor at least |
|---:|---:|---:|
| 96 | $6.696\cdot10^{-15}$ | 1.00005 |
| 160 | $1.406\cdot10^{-25}$ | 1.31 |
| 279 | $5.280\cdot10^{-46}$ | 5.53 |
| 500 | $1.209\cdot10^{-84}$ | 12.94 |
| 1,000 | $3.671\cdot10^{-173}$ | 66.58 |
| 2,000 | $6.683\cdot10^{-351}$ | 172.8 |
| 3,000 | $1.356\cdot10^{-530}$ | 5,274 |
| 4,096 | $4.353\cdot10^{-728}$ | 260,717 |
| 10,000 | $3.365\cdot10^{-1795}$ | — |
| 30,000 | $1.579\cdot10^{-5421}$ | — |
| 65,536 | $8.374\cdot10^{-11876}$ | — |

**49–279.** The [radial certificates](a18/README.md) reuse compact angular kernels through dimension 160, with special treatment of the origin and support in 51D. Above 160 these witnesses require only the radial inequality of [Cohn and Elkies](https://arxiv.org/abs/math/0110009).

**280–1,260.** We use the [high-degree witnesses](a56/README.md) with a smaller exclusion radius. The [integer audit](a30/high/README.md) checks both polynomial signs, including the unbounded tails. It subdivides into 14,235,355 finite intervals. This route does not need an optimizer or a floating-point root count.

**1,261–12,288.** In the [multiplier proof](a36/README.md), different harmonic degrees receive different weights. We combine the angular estimate with logarithmic averaging over radii. Above 4,096 a [contraction argument](a36/high/proof.md) lets a single polynomial serve up to 119 successive dimensions. Substitution of a smaller multiple of the angular variable changes both the permitted angle and the polynomial's mean. A recurrence checks the transformed coefficients. The 78 certificates cover 8,192 dimensions.

**12,289–65,536.** The [representation graph proof](a35/README.md) uses Chapter 2 of [Ten Advances](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=50). Integer vectors suffice to verify the matrix inequalities. The archive includes the vectors and proof parameters. The trials use up to three ambient rows here.

**65,537–99,999,999.** The [next 2,356 intervals](lead/continuation/README.md) use up to five rows. We integrate over shifts so that rounding errors in several coordinates have zero mean. We sum the last coordinate as a short discrete distribution, since its typical size can be less than one. The verifier encloses a whole interval of dimensions at once.

<!-- page -->

# The exponent in high dimensions

Write $\beta=\log_2(2\pi/e)/2$ and $\gamma=\beta\log 2$. The [all-dimension estimate](lead/continuation/README.md) is
$$
 \Delta_n< e^{-\gamma n}
 \min\left\{e^{2.837n^{1/3}},\
 n^{-1/8}e^{2.8596n^{1/3}},\
 n^{-1/3}e^{2.8991n^{1/3}}\right\}.
$$
The correction to the logarithm is sublinear. For example, [direct comparisons](rates.md) give $\Delta_n<2^{-.60n}$ for every $n\ge27\,433$, and $\Delta_n<2^{-.6043n}$ for every $n\ge8\,195\,000$.

## How far representation graphs can go

The [mixed construction](a35/beyond/mixture.md) gives
$$
 \log\Delta_n\le-\gamma n+\alpha(\pi^2 n/6)^{1/3}+O((\log n)^2),
$$
where $\alpha=2.3381\ldots$ is the ground energy for $-d^2/dt^2+t$ on the positive half-line with a Dirichlet condition at zero. The coefficient of $n^{1/3}$ is about 2.76003. We obtained a [matching leading correction](a35/beyond/lower.md) in a specified family of graphs.

For ordinary annular projection a [matrix entropy inequality](a35/beyond/sharp.md) gives an [obstruction](a35/beyond/universal.md) even with arbitrarily many rows and stabilizer types. The bound produced by that formula cannot be smaller than $\sqrt n\,e^{-\gamma n}/10$ in the stated regime. The obstruction concerns that proof method. It places no lower bound on packing density.

## A strict improvement to the exponential rate

The other approach exploits positivity twice, in physical space and after Gaussian Fourier inversion. It builds on the crossing argument of [Peng and Wu](https://zenodo.org/records/25408059) and the packet estimates of [Tanaka](https://hexagonmath.org/pdf/2612.05232v1). These sources motivate the method. Our results give explicit constants and finite thresholds.

After normalization, the two positive measures give different estimates on the edges of a complex strip. The main difficulty lies near two slits, where an estimate for a Gaussian matrix at a complex parameter is needed. The [secant packet](a37/ratio/secant/README.md) uses a positive radial density with a rational Laplace transform correction. Bounds along 31 vertical lines, together with spherical cap estimates, cover the range of distances. This controls the ratio of imaginary and real parts down to 2.031 with a specified correction for modulus.

The [final contour](lead/adaptive/README.md) moves both sides of each slit. A polynomial adjusts the available estimate as height changes. Symmetric groups of poles lie in regions excluded by the contour. Their weights increase the derivative of the tilt at zero, which determines the exponent gain. We bound the change along each segment using first derivatives. A [second implementation](a52/adaptive/README.md) checks the geometry and the original seven exponent thresholds.

The [revised cutoff](lead/adaptive/threshold.md) gives a rate of $0.60440288$ from $10^{15}$. Moving the [left boundary](lead/adaptive/near.md) closer to the minimum brings the rate to $0.604402888$ from $10^{18}$. The final numbers were checked with Arb and again with integer interval arithmetic.

<!-- page -->

# Sharp density with local structure

In this section and the next, minimum separation is $\sqrt2$ unless stated otherwise. **Number density** counts centers per unit volume. **Center density** is number density times the packing radius to the $n$th power. To obtain occupied fraction multiply center density by $V_n$. These normalizations matter when comparing to the earlier tables.

## Defects in the contact configuration

At a site call the configuration good if, after one orthogonal change of coordinates, every root vector of the indicated system points within distance $\epsilon$ of a distinct neighboring site. The roots have squared length two. All other sites are bad.

Suppose that each bad site has at most $B$ **other bad sites** within Euclidean distance $3/2$. Then the maximum upper number density is as follows. No initial good site needs to be assumed.

| Dimension | Root system | Roots | Maximum $\epsilon$ | $B$ | Sharp number density |
|---:|:---:|---:|---:|---:|---:|
| 5 | $D_5$ | 40 | $10^{-85}$ | 19 | $1/2$ |
| 6 | $E_6$ | 72 | $10^{-36}$ | 39 | $1/\sqrt3$ |
| 7 | $E_7$ | 126 | $10^{-36}$ | 71 | $1/\sqrt2$ |

The matching root lattice is the unique periodic maximizer up to isometry. The caps are sharp for this uniqueness conclusion. [Periodic examples](a48/layers.md) attain the same density with a positive proportion of defects when the cap increases by one. Whether the density bound itself survives those larger caps is open.

The proof has two parts. Without a site surrounded by enough good sites, double counting gives a bound on the average number of close pairs. A [Fourier test](a48/low.md) then gives a strict density gap. Otherwise aligned root configurations propagate, and a quantitative volume estimate handles errors and omissions. See the [5D proof](a48/density.md), [6D refinement](a47/stars/strong.md) and [7D refinement](a47/stars/seven.md).

## Missing directions

A second theorem assumes a nonempty selected subset. At each selected site require only 36, 66 or 118 of the corresponding 40, 72 or 126 root directions to be represented by other selected sites, within a sufficiently small uniform positive error. The same sharp densities and periodic uniqueness follow for the [entire packing](a11/extension.md). The 5D threshold can be [lowered to 35](a48/outside.md) if all sites are selected or the remaining sites have the stated 17 contacts with the subset.

## Four-dimensional stability

At separation two, write $W_x$ for the sum over other centers $y$ of $((2\sqrt2-|x-y|)_+/(2\sqrt2-2))^3$. For a finite set of centers $X$ the [union inequality](a49/FOUR.md) is
$$
 \left|\bigcup_{x\in X} B(x,\sqrt2)\right|-8|X|
 \ \ge\ \frac{5430}{29999}\sum_{x\in X}(24-W_x).
$$
This strengthens a surplus coefficient in a previously studied dimension.

<!-- page -->

# Sharp and near-sharp layer theorems

Let $D_d$ consist of integer vectors in $d$ dimensions with even coordinate sum. A complete layer is a translate of a rotated copy of $D_d$ in a fixed parallel $d$-space. Its internal covolume is two. Shifts and frames can differ between layers. The conclusions below depend on the indicated structure.

## Dimension nine

For complete $D_7$ layers over the plane with arbitrary shifts and independent orientations, upper number density is [at most $10000/9911<1.009$](a07/general2/README.md). The proof gives area at least $9911/20000$ per ordinary projected Voronoi cell in a disk of radius $9011/16384$. A [six-layer example](a07/general2/motif.md) has cell area below .49761, so a lower bound of $1/2$ on every ordinary cell would fail.

The sharp bound **one** does hold with several additional hypotheses. Here is [one local criterion](a60/signs.md). Test only projected pairs at squared separation below 1.2499 that occur with a third site in a common open disk of radius $1/\sqrt2$. For each such pair all internal differences must be within $10^{-34}$ of some orthogonal copy of $\tfrac12\mathbb Z^7$. The copy may depend on the pair. Another [nearest-neighbor criterion](a46/continuous/caps/README.md) allows continuous shifts. Among [periodic equality examples](a46/rotated/periods.md) there is one with no translation period of minimum center distance.

## Dimensions fourteen through twenty-three

In 14D consider full $D_{13}$ layers over a line. Suppose that for each five layers in a window shorter than $1/2$ there is a common orthogonal decomposition into subspaces of dimensions at most four, with frames chosen independently in each. We prove that no such window can contain five occurrences, allowing arbitrary shifts and repeated heights. Thus the [sharp upper number density is four](a17/rotation/blocks.md). This is a geometric restriction on frames. It leaves out general rotations in 13 dimensions.

A [second theorem](lead/line/rank.md) allows rotations mixing all thirteen coordinates. On each pair delete the axes shared by its frames. Require the two remaining integer grids through zero to have intersection of rank at most one. Even translations of one layer modulo the other then approximate any prescribed offsets on all but at most one remaining coordinate. Counting shared axes across the five frames gives the same sharp density. These tests are alternatives and can vary from window to window.

The key count in the block proof concerns ten pairs. In doubled coordinates each common axis has total circular distance at most six by averaging over semicircle cuts. Small rotating blocks either save enough to force a contradiction immediately or have very specific frames. The hardest cases couple a three-space reflection to one or two Hadamard blocks. Independent enumerations check [291,720 and 79,990,848 configurations](a60/line/coupled/README.md).

In 15D a [perturbation theorem](a17/rotation/fifteen/general.md) gives sharp number density eight with up to three independent half-integral four-dimensional frames and shifts within Euclidean distance $1/1008$ of a translated common half-grid. The [slicing results](a17/rotation/fifteen/slices.md) in 15D and 16D apply with either 14D test. The [full table](a17/layers.md) gives sharp bounds for specified complete-layer families in every dimension 14–23. The 20D arbitrary-base case uses an external 4D result.

<!-- page -->

# Further results and checks

## Twenty-six and twenty-eight dimensions

In 26D let the Kummer configuration have minimum distance $\sqrt{32}$. For a competitor with at least this separation, require that around each occupied site the sites at distance strictly below 30 can be labeled by distinct Kummer sites, up to a local isometry and a sufficiently small uniform positional error. [The radius-30 theorem](a47/kummer.md) bounds its density by that of the model, with equality among periodic competitors only for a congruent copy. The orientation may vary locally and the hypothesis has no limit on vacancies. The positive tolerance is existential. The [underlying stability method](a10/README.md) applies to specified models through dimension 31.

In 28D consider any union of translates of $4D_{28}$ contained in the set of integer vectors whose coordinates all have the same parity. Allow any packing radius. The [sharp maximum center density is one](a16/README.md). Arbitrary nonlinear choices of the translates are allowed. The two binary word sets at equality must be affine 14-spaces with mutually dual direction spaces and minimum distance at least eight. [Stability](a49/README.md) holds above center density $32199/32768$, where the centers extend to a maximizer. In a larger family with two parity patterns at Hamming distance 24, the remaining upper bound is [36560/32768](a49/RESIDUAL.md). The question of exceeding one there remains open.

## How to check the work

The companion archive contains the full proofs and numerical witnesses. The main entry points relative to its root are as follows.

* **sprint/REPORT.md** gives this report with links to the detailed proofs.
* **sprint/results.csv** lists the individual bounds, the selected proofs and the witnesses.
* **sprint/rates.md** explains thresholds and how to query a dimension.
* **sprint/REPRODUCE.md** lists versions, external inputs and the full replay commands.
* **sprint/README.md** records the triage, the sixty research assignments and progress.

From the archive root, after installing the dependencies, run the following for a short check and a sample query.

~~~sh
python -B sprint/replay.py --scope table
python -B sprint/density.py 5 16 4096 65536 1000000
~~~

For all the numerical groups use the same replay command without the scope option. The checks include sign tests on entire intervals and tails, matrix positivity, finite case enumeration and comparison of the selected decimal endpoints. The arguments linking these calculations to packing bounds are in the proof notes. The most useful outside review would examine those reductions, particularly the analytic continuation and positive-kernel estimates for the exponential rate.
