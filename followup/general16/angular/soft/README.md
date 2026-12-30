# Testing the contact-cost route

The aim is the sharp unrestricted packing bound in 16 dimensions. The soft kissing problem asks for an upper bound on the weighted number of neighbors, below squared distance six, of a site in any packing. Squared distances start at four throughout this directory.

## Results at a glance

* **[Balancing 72 shared contacts](incidence/score/link/motion.pdf)** · [Tests and verification](incidence/score/link/README.md). A smaller weight gives the 280 test for independent motions of Barnes–Wall and two families including nonlattice examples. Theorem 4 combines local fits with deficient stars. The density criterion needs an additional rule on longer distances.

* **[Compression of the second shell](incidence/score/strain/compression.pdf)** · [Tests](incidence/score/strain/README.md). The 280 condition holds under explicit small affine strains of complete even examples. A second version works with different choices at each site and gives credit for missing neighbors.

* **[Weighted common neighbors](incidence/score/score.pdf)** · [Tests and proof](incidence/score/README.md). A weighted mean of at most 280 gives the sharp density under either of two distance rules. One allows all squared distances through ten. A correction from actual triangles recovers the entire first-order volume loss near the covered reference packings.

* **[Counting contacts through common neighborhoods](incidence/chords.pdf)** · **[Only one general gap](incidence/gap/README.md)**. Three estimates price contacts above 4320 by chords seen inside a shared neighborhood. A fourth permits every squared chord from six to sixteen outside shared neighborhoods. Inside, it suffices that reflection in the midpoint of the touching pair still gives a packing after adjoining the images.

* **[An unrestricted upper bound of 0.022423511124468](../../tier/README.md)**. Five counts from the individual spheres and mixed groups below improve the general density bound by about 0.0216%. The count for a whole first annulus still needs improvement.
* **[2160 lines via signed common neighbors](incidence/README.md)**. The absolute products may range over a continuum up to $1/4$ and may also equal $1/2$. The extra condition tests pairs with a common neighbor at absolute product $1/2$.

* **[At most 533 common contacts](wedge/joint/contacts.md)** for any pair in a packing. [Two weighted estimates](wedge/joint/split.md) cover mixtures of radii. They use a three-point angular test and a separate radial pair test. The wider estimate improves the [first-annulus average](mean/README.md) to **below 8031**. The [budget calculation](mean/prices.py) also limits how far a reduction of the common-contact count alone can go.

* **[Signed first annulus](signed/README.md)** · [Paper](signed/ring.pdf). The signed inequality now covers all legs through six. It improves both sides of the original averaged inequality. The new estimate decreases by at least 81% of the normalized volume loss to first order near Barnes–Wall. A local correction gives a factor $3901/4096$ near every reference as in [the volume argument](slopes/README.md), even with inward crossings at six.
* [Joint neighborhoods of a contact](edgepair/README.md). Two numerical tests, with no bound from the new constraints. The strongest apparent gain was sensitive to angular sampling.

* **[Signed chords](slopes/README.md)** · [Paper](slopes/slopes.pdf). The positive costs of the full-annulus theorem exceed the available tail by a factor of 17 on dilations of Barnes–Wall. A second inequality retains both signs for legs through squared length 4.05. It recovers 94.9% of the volume loss to first order even in nonperiodic deformations.

* **[Global average](mean/README.md)** · [Paper](mean/weights.pdf). The mean score drops to less than 8049 through squared distance six, counting arbitrary mixtures. There is a quadratic penalty for deviations. With only this shared-neighbor cap in addition to the pair tests even the contact sphere costs more than 7842.42.
* **[Two common-neighbor bounds](wedge/README.md)**. For every fixed pair, each weight has total strictly below 576. Exact common contacts count as one and the wider weight remains positive below a sum of squared lengths of 9.2.
* **[The whole first annulus](whole/README.md)**. The sum of positive contact costs over any one neighborhood through squared distance six is less than 8319 at every coefficient from $24576/5$ up. With only pair inequalities of this form even the contact sphere costs more than 8313.78.
* **[Inverted caps](caps/README.md)** · [Paper](caps/caps.pdf). A second angular inequality for the full first annulus permits arbitrary common contact counts on $(6,8)$ and $(10,12)$. It gives the sharp bound under a distance rule and a weighted test for long chords starting at fourteen.
* **[Full annulus](full/README.md)** · [Paper](full/soft.pdf). Theorem 1 gives the weighted count on the entire first annulus, with a price only on opposite chords in $(6,8)$ and $(10,12)$. Theorem 2 gives the sharp conditional density result. Its hypotheses allow distances throughout $[4,10]$ with a mean condition on shared neighbors for pairs between six and eight.
* **[Enlarged spheres](shell/README.md)** · [Mixed weights](weighted.md) · [Four groups](grouped/README.md). Three exact neighborhood bounds and a simultaneous near-contact estimate. The positive part of the score at 5320 is below 7220 through squared radius 4.019 and below 7244 through 4.024.

* **[One center](annulus.pdf)** · [Source](annulus.tex). Around the entire Barnes–Wall contact shell the next squared radius is at least $16/3$. Exactly 61,440 positions are possible there and 4,096 of them fit simultaneously. Thus $4,320$ fails for the single-site score even at coefficient 5800. At coefficient $24576/5$ the score exceeds 4,467. This count could be larger.
* **[Two averaged inequalities](flux/README.md)** · [Paper](flux/flux.pdf). They cover every extra neighbor of squared radius from $5.25$ or $16/3$ to six, with explicit costs on the right. The proof uses the change of center in an actual packing. In row B a sufficiently small weighted mean common-contact count on $(6,8)$ gives the sharp density bound under a band condition allowing all of $[16/3,8]$.
* **[Fourier cost of a single star](annulus.pdf#page=5)**. With any single test function with nonnegative transform and the full local cost through squared distance six bounded separately at each site, the resulting density upper bound cannot go below 0.01495. This exceeds Barnes–Wall by more than 1.64%. [One radial measure](profile.txt) has positive spectrum at this density and the exact local radial data of our example. Its opposite chords fail a necessary averaged condition, even allowing contact lengths to vary up to squared distance 4.04. It gives no improved packing.

### Verification

Run the following command from this directory. It compares the stored logs, including independent checks of the angular certificates, the two seed evaluations and the two Fourier sign verifications. Use Python 3.10+ with NumPy, SciPy and python-flint and a C++17 compiler. Keep the directory layout including the existing [prices script](../../defect/interpolate/full/even/quad/reverse/pay/prices.py) and [geometric allowances](../record/kr/upper_bounds/common.py). No solver or lattice optimality proof is needed.

~~~sh
bash check.sh
~~~

[Polar frame](polar.py) · [8,416 neighbors](annulus.py) · [Cost of the stretch](hole_cost.py) · [Fourier test](spectrum.py) · [Other Fourier test](spectrum_cross.py) · [Chord test](separate.py) · [Perturbed test](perturb.py) · [Transfer certificates](flux/README.md).

## Pair profiles · 30 December, 08:47 UTC

The reader suggested looking at the first positive band of the [contact kernel](../../defect/interpolate/full/even/quad/reverse/reverse.pdf). Put $C=24576/5$ and $G_c=cf-A$ as in that paper. For periodic packings, center density $\rho$, the mean per center of $\sum_{y\ne x}G_c(x-y)$ is at least $4320+c(16\rho-1)$ for $c\ge C$. The difference is the Fourier contribution away from zero. The same lower bound up to vanishing errors applies on large windows realizing the upper density. Thus 49.152 units of **total signed cost** at $C$ cover a percentage point relative to Barnes–Wall. One contact costs one. Estimates just on the contact count or on a truncated score do not translate directly.

[Numerical accounting](profiles.log) at $c=C$. The last column subtracts the required cost from the computed cost. The signed tail column sums the bands starting at six. All numbers are diagnostic.

| Profile | $16\rho$ | Contact | $(4,6)$ | Tail | Total | Slack |
|---|---:|---:|---:|---:|---:|---:|
| [Sampled flat fit](../../flat/README.md) | 1.524897 | 7258.71 | 53.79 | −398.30 | 6914.20 | 14.23 |
| [Symmetric three-point witness](../../uniqueness/cyclic/README.md) | 1.032 | 4846.08 | 0 | −242.07 | 4604.01 | 126.72 |
| [Pointwise three-point witness](../../uniqueness/allradii/README.md) | 1.024016 | 3174.95 | 1577.21 | −291.44 | 4460.72 | 22.68 |
| Continuous reference at $1/16$, starting at radius two | 1 | 0 | 1857.37 | −155.59 | 1701.78 | −2618.22 |

The reference is only a scale comparison. The first row uses the dual multipliers of the **sampled optimization** preceding the final radial replacement. It need not be a positive Fourier measure and need not extend to all radii. The middle two profiles are from the proved obstruction criteria, each of which imposes different inequalities from the flat optimization. None is a packing. The flat contact population is already impossible by the [6999 bound](../record/README.md).

[Code](profiles.py) and [kernel](kernel.py). The regularized quadrature removes the principal term at squared radius four, given by $2\exp(4\pi y)$ in the Laplace integrand for $G_C$ after the sine is factored out. The script integrates this term for $y>1$ analytically. It samples heights from 0.016 to 16. The displayed profile totals use squared radii below 100 only. Repeating at two quadrature orders is a consistency check. No validated quadrature or error bound is claimed. In the first row the short multipliers use the radial scaling in the [numerical search](../../flat/fit.patch). Include both the multiplier of the long-edge sign and twice the share times the multiplier of the two-vector constraint. The latter is important on $(6,8)$.

## Can one pay for the rest?

Take $w_c(s)=\max(0,G_c(\sqrt s))$ on $[4,6]$, zero elsewhere in the separated range. Suppose its total per site were known to be at most $U$ on average. Look for an auxiliary function $F$ with nonnegative transform and $F(\sqrt s)\le\lambda w_c(s)$ on $s\ge4$, $\lambda\ge0$. This gives
$\rho\widehat F(0)\le F(0)+\lambda U$.
The [sampled test](transfer.py) optimizes the right side relative to $\widehat F(0)$ in a Gaussian times Laguerre basis. Thus one can account for the entire tail by changing the Fourier function. It still faces the [fixed-radius obstruction](../../uniqueness/ranges/README.md).

| Hypothetical $U$ | Trial ratio at $C$ | At 5300 | At 5500 |
|---:|---:|---:|---:|
| 6999 | 1.49019 | 1.49019 | 1.49311 |
| 7100 | 1.50681 | 1.50681 | 1.50930 |
| 7200 | 1.52314 | 1.52314 | 1.52524 |
| 4320 | 1.00639 | 1.01448 | 1.03651 |

[Log](transfer.log). For 6999 through 7200 even $c=5300$ appears feasible at essentially the same objective as $C$. This may allow a steeper and easier weight. The four hypotheses and the proposed transfers are all unproved. A new weighted result should be tested jointly with the flat criterion as well. Improving the general upper bound and proving sharpness are different targets.

To reproduce the experiments here, use Python 3, NumPy, SciPy and mpmath with one BLAS thread.

~~~sh
python kernel.py
python profiles.py
python transfer.py
~~~
## First geometric step
[Stronger caps](caps.md) retain the original ramps on the entire interval of squared radii from four to 4.055. The bound improves on 60 of 159 hats. [Check](caps.py) · [Log](caps.log).

[Inversion of the annulus](inversion.md) retains the unit-vector cutoff, all 195 tilted tests and the rank saving. An explicit argument by varying two diagonal entries keeps the dimension-fourteen cubic bound with a loss on the height of the ramp. The [exact mesh comparison](mesh.py) checks all 159 common-neighbor entries against the original code. Of these, 79 use the same obtuse projection count and 74 the same cubic integer with the adjusted ramp. Six are trivial. Run with `python -ISB mesh.py`. The next issue is positivity of the kernels, since the inverted sites have norms from $\sqrt{2/3}$ to one.
