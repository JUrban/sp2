# Sphere packing in dimension 16

[One-page reading guide](highlights.pdf) with links to the public drafts at revision `1dc34bd`.

**[The lattice sphere packing problem in dimension sixteen](lattice/lattice.pdf)** · [Source](lattice/lattice.tex) · [Verification guide](lattice/README.md). The research draft gives a computer-assisted proof of optimality and uniqueness of Barnes–Wall **among lattices**, with no restrictions on the lengths beyond the packing condition. The proposed optimum is $\pi^8/(8!\,16)=0.01470816439743\ldots$. The [first](lattice/check.py) and [second](lattice/crosscheck.py) arithmetic implementations both pass. Both were written as part of this project. The mathematics and code are open for independent scrutiny.

For **arbitrary packings** the strongest upper bound in this directory is **[0.022477587950648](universal/README.md)**. The general sphere packing problem in dimension sixteen remains open.

The proof combines [cyclic summation on triangles](cyclic/argument.md) and [rounding using characters](rounding/lemma.md). The earlier [four-test argument](rounding/README.md) is a longer version. The [initial counting argument](residue.md), [joint length and angle bound](partner.md), [weighted count](star.md), [four-vector transfer](quad.md) and [bound of 0.014743902978020](cyclic/README.md) are intermediate results. The paper includes the full argument and all coefficients.

**[Weighted exceptions](annulus/weighted/weighted.pdf)** · [Source and checks](annulus/weighted/README.md). For unit balls the sharp bound follows if all squared distances below **11.942** are 4, 6, 8 or 10. The full result needs only the restriction to 4, 6 or 8 below 10, together with a test at centers with more than 3900 contacts. There the allowed mean weighted degree among contacts without opposites is 45, with a more generous condition through 4020 contacts. The weight decreases to zero as squared distance approaches 10 or 12.

**[Mean exception counts](annulus/average/average.pdf)** · [Source and checks](annulus/average/README.md). For general packings require squared distances below 10 to belong to $\{4,6,8\}$. At any center with more than 3320 contacts join pairs of its contacts at squared distance strictly between 10 and 12. The proposed sharp density bound holds when the mean degree among contacts without an opposite is at most 32 at each such center. For 3321 to 4010 contacts the paper gives a weaker sufficient condition as well. Theorem 1 allows a small positive tolerance. The [maximum-degree version](annulus/defects/defects.pdf) and the [no-exception version](annulus/wide/wide.pdf) are earlier steps. See also the [comparison with dimension four and the four-center experiments](four/README.md).

**[A range of angles](annulus/angles/angles.pdf)** · [Source and checks](annulus/angles/README.md). This extension permits the entire interval of squared distances from 12 to 14 between centers touching the same ball. In the exact version, distances in square below 10 must be 4, 6 or 8. Pairs with a common touching neighbor and squared distance above 10 must have squared distance in $[12,14]$ or equal to 16. The sharp upper bound follows under these tests with a small positive tolerance. A dimension estimate replaces an earlier semidefinite bound on a count of nonintegral products.

**[Contact segments](annulus/segments/segments.pdf)** · [Source and checks](annulus/segments/README.md). The sharp bound holds in the proposed argument when every squared distance below 10 between distinct centers is 4, 6 or 8, and two balls touching the same ball have centers at squared distance 4, 6, 8, 10, 12 or 16 from each other. The contacts may be unpaired. The argument allows a small positive tolerance and includes a proof of integrality for products against any neighbor at squared distance eight when the contact set is full.

**[Paired contacts](annulus/paired/paired.pdf)** · [Source and checks](annulus/paired/README.md). The new draft gives a sharp bound when every squared distance below 10 is 4, 6 or 8, and each contact has an opposite at the same center. Both rules allow a small positive tolerance. Summing over whole contact lines gives a different tradeoff from the four-distance theorem below. The proof includes a count of the contact lines with nonintegral products against any given neighbor at squared distance eight.

**[Four short distances](annulus/twelve/twelve.pdf)** · [Source and verification](annulus/twelve/README.md). For unit balls, the new draft reduces the cutoff on squared distances to **12**. In the exact version the permitted squared distances below 12 are 4, 6, 8 and 10. The argument allows a sufficiently small positive tolerance and gives the sharp Barnes–Wall density even for nonperiodic packings under this hypothesis. The key is to add two signed Fourier contributions at reflected squared distances before estimating them. The proof uses [the joint count at 4 and 6](annulus/six/six.pdf), [the local integrality lemma](annulus/ten/ten.pdf) and a new completion result for 4319 contacts.

**[Five short distances](annulus/short/short.pdf)** · [Source and checks](annulus/short/README.md) · [Base paper](annulus/annulus.pdf) · [Modular kernel and stability](modular.pdf). Among arbitrary unit-ball packings with all squared distances below 14 sufficiently close to even integers, the proposed sharp bound is the Barnes–Wall density. There are no restrictions at or above 14. The proof controls long pairs by reflecting through contacts and comparing angular averages on three spheres. It gives a quantitative contact-deficit estimate for the exact distance condition. The allowed tolerance is positive and unspecified.

**[Two translates and three layers](translates/translates.pdf)** · [Source and checks](translates/README.md). For unit balls and centers $L\cup(t+L)$ put $\beta_*=\operatorname{dist}(2t,L)^2/4$. The method gives density below $0.014675721062711$ for $\beta_*\ge0.862$ including the addendum. The [improved stability argument](sparse/sparse.pdf) covers $\beta_*\le0.003364$. For three distinct translates $L,t+L,2t+L$ the upper bound is $0.0166303640804055$. See also the [third-layer argument](translates/third.md).

## Sharp results

* **[Rigidity of E8 layers](layers/layers.pdf)** · [Source and example](layers/README.md). Above an $E_8$ base, any arrangement of full rotated and translated $\sqrt2 E_8$ layers with minimum separation two must use a common finer $E_8$ in the second factor and repeat modulo $2E_8$ in both. The proof gives a finite array classification. These packings and the binary-code family in the modular paper have the Barnes–Wall shell counts and spherical 7-designs around every center. The argument requires no computer verification.

* **[Rounding and stability, including vacancies](sparse/sparse.pdf)** · [Source and checks](sparse/README.md). For unit balls the Barnes–Wall bound holds for centers within **0.029** of a lattice of covolume greater than eight. The labelling lattice can have packing minimum below two, the occupied subset can be nonperiodic, and no bound on vacancy fraction is assumed. The proof isolates Barnes–Wall among perfect lattices of minimum length two through covolume **16.11**. For two or three translates in progression it covers displacements of the second or third multiple from the period lattice up to **0.116** or **0.087** respectively.

* **[The first two determinants of even rootless lattices](gauss/mixed/gap.pdf)** · [Source and checks](gauss/mixed/README.md). In rank sixteen the proposed values are **256 and 512**. The first is unique up to isometry. The second is attained by [a two-layer construction](gauss/mixed/construction.md). The argument uses quadratic Gauss sums modulo two and three, orthogonal sections, and counts of roots in extensions.

* **[Earlier stability theorem, allowing sublinear displacements](stability/stability.pdf)** · [Source and checks](stability/README.md). For unit balls the Barnes–Wall bound holds if the centers are within 0.01 of a lattice of covolume greater than 8. The lattice need not give a packing and the occupied subset can be nonperiodic. The proof gives a gap for perfect lattices through covolume 16.013 and a bound for two translates when twice the translation is within 0.04 of the lattice.

* **[The lattice kissing number in dimension sixteen](kissing/kiss.pdf)** · [Source](kissing/kiss.tex) · [Verification guide](kissing/README.md) · [Integer matrices](kissing/equality.json). The draft proves a maximum of **4,320 shortest vectors**, with equality only for the Barnes–Wall lattice up to similarity. There is no gap assumption. A three-point inequality sums contributions around contact triangles. At equality the inner products are integral and the shell is a spherical 7-design. A count modulo twice the lattice gives an orthogonal frame. Two exact verifiers, [on simplices](kissing/sharp.py) and [on boxes](kissing/sharp_cross.py), passed. This result concerns contacts and leaves the unrestricted density question open.

* **[Unique optimality for squared lengths four or at least 4.85](characters/gap.md)** · [Character lemma](characters/support.md) · [Verification guide](characters/README.md) · [Search and replay](characters/search/README.md). The two addenda to the paper below use the three partitions of a zero-sum quadruple and the kernels of finite-order characters. The stronger theorem includes the endpoint $97/20$. Both verifiers passed and the numerical search reproduced the rounded coupled certificate byte for byte.

* **[Unique optimality for squared lengths four or at least five](five/five.pdf)** · [Source](five/five.tex) · [Verification guide](five/README.md) · [Optional search](five/search/README.md). A common-neighbor count couples the projected angular test to the Poisson estimate. A deletion lemma forces integral inner products. This improves the 16/3 theorem below and includes the endpoint five. The proof also gives an existential perturbation of both endpoints.

* **[One interval down to 16/3 for lattices](bridge.pdf)** · [Source](bridge.tex) · [Verification guide](bridge-replay.md) · [Certificates](bridge.json). Barnes–Wall is the unique optimum among lattices in which every nonzero squared length is four or **strictly greater than 16/3**. The argument pairs the two outputs of every contact pair inside a Poisson inequality. It bounds the total error in rounding the Gram matrix, then counts contact triangles to show that at most 279 rows fail additivity. The remaining rows determine an even integral form. All coefficient lists are in the paper. See [primary arithmetic](bridge.log), [independent verification](bridge-cross.log), and [graph estimates](bridge-graph.log).

* **[A single gap down to 5.95 for lattices](angle.pdf)** · [Source](angle.tex) · [Two Fourier certificates](angle_fourier.py) · [Full arithmetic check](angle_check.py) · [Independent check](angle_cross.py). If every nonzero squared length is four or at least 5.95, Barnes–Wall is the unique optimum up to isometry. Under the same gap condition, 4258 shortest vectors of squared length four force an even lattice generated by these vectors. A balance between complementary inner products improves the count in each residue class. A spectral argument on triangles of shortest vectors then shows that rounded Gram entries come from a bilinear form. The last section gives a small further relaxation of both endpoints by compactness, with no numerical value for the change. See the [numerical search](angle_search.py), [primary output](angle.log) and [cross-check output](angle-cross.log).

* **[Modular Fourier proof and finite intervals](modular.pdf)** · [Source](modular.tex). For unit balls the Barnes–Wall answer is sharp for arbitrary packings if every squared distance is in $[4,6],[8,10],[12,14],\ldots$. The paper shows that excluding just finitely many of the gaps, each shortened a little at both ends, suffices. It gives existence of the number and shrinkage of these gaps. It also classifies periodic equality and proves stability. This proof uses a function built from the logarithm of the elliptic modular lambda function and has no computational steps. The [Fourier construction](theta.md) and [localization argument](finite-bands.md) are also available as notes. A [numerical diagnostic](theta_check.py) compares both Laplace formulas with direct order-seven Hankel quadrature in [this log](theta_check.log).

* **[One gap for lattices](onegap.pdf)** · [Source](onegap.tex) · [Self-contained Python checks of both Fourier functions](onegap_check.py) · [Graph argument](parity.md). For unit balls the Barnes–Wall lattice is uniquely optimal among lattices whose nonzero squared lengths are 4 or at least 6. A residue count and graph inequalities show that at least 4288 shortest vectors under this hypothesis imply an even lattice generated by its shortest vectors. The [quantitative extension](shortgap.md) lowers 6 to 5.99975 by lifting rounded inner products to linear functionals. This strengthens the [cutoff at 7](seven.md) and [earlier cutoff at 8](lattice-gaps.md). The proof shows the contacts must generate any competing lattice. A [45th degree polynomial](contact.json) also forces mean contact count above 4287 in a periodic packing with squared distances 4 or at least 6 and number density at least $1/16$.
* [Standalone proof, including the integer certificate](sharp16.pdf) · [LaTeX source](sharp16.tex) · [Python checker](certificate16.py). For balls of radius one, suppose every pair of centers within distance 2000 has squared distance within $\epsilon$ of an even integer, for a sufficiently small fixed $\epsilon>0$. The draft proves exact Barnes–Wall optimality under that hypothesis. It classifies the periodic cases of equality, gives a nonlattice example and bounds average local error in terms of the density loss. Sections 2–3 suffice for the case of exact even squared distances at every range. The tolerance in the local theorem is existential. The argument does not show that an unrestricted optimizer satisfies any such condition.
* [Layers with vacancies](fibers.md). Above each base position in an orthogonal $8+8$ decomposition take a subset of a translated and rotated $E_8$. In the minimum-distance-$\sqrt2$ normalization, the bound is sharp if each layer retains more than $6/7$ of its template. The note gives lower thresholds under additional hypotheses on the relative orientations.

The two-point Fourier method alone has a [known obstruction](https://arxiv.org/abs/1909.04772) to unrestricted sharpness in dimension 16. In the proof for distances close to even squared lengths, a Poisson inequality on the generated lattice is combined with a local bound of 32 on the number of occupied root neighbors. Equality in the latter uses the Gram rank argument. In particular a pair can have inner product $-1$ before unit normalization. An earlier argument claiming only orthogonal or antipodal pairs was corrected in revision `bffe19d`.

To check the arithmetic from this directory run the following commands. The primary Python checks use only the Python 3.8+ standard library. The cross-checks use SymPy to verify the polynomial signs independently by a Laguerre recurrence and Sturm counts, and to recalculate the graph estimates. See the [one-gap check output](onegap-cross.log). The rest of the proof calls for mathematical review.

~~~sh
python -B angle_fourier.py
python -B angle_check.py
python -B angle_cross.py
pdflatex -halt-on-error angle.tex
pdflatex -halt-on-error angle.tex
python -B onegap_check.py
python -B parity_check.py
python -B onegap_cross.py
python -B shortgap_check.py
python -B shortgap_cross.py
pdflatex -halt-on-error onegap.tex
pdflatex -halt-on-error onegap.tex
python -B certificate16.py
python -B even_cross.py --paper
pdflatex -halt-on-error sharp16.tex
pdflatex -halt-on-error sharp16.tex
~~~

[even.md](even.md), [equality.md](equality.md), [perfect-rigidity.md](perfect-rigidity.md), [local-stress.md](local-stress.md), [localize.md](localize.md), [tolerance.md](tolerance.md) and [finite-tolerance.md](finite-tolerance.md) record intermediate arguments. The PDF brings the arguments together and supersedes these notes. Its smaller integer coefficients come from rounding the original [degree-57 witness](even.json) after division by $2^{54}$.

## Unrestricted upper bounds

The [previous work](../d16/README.md) includes the supplied Opus data, credits, and the proof up to 0.022860998147921. Each file below gives an upper bound on the occupied volume fraction. The improvement from that starting point to the last row is about 1.68 percent.

| Change | Strict upper bound | Certificate |
|---|---:|---|
| Charge angular excess to the distant edge | 0.022840619899835 | [mid](mid.json) |
| Count an additional layer of neighbors | 0.022818349799942 | [layers](layers.json) |
| Shift the projected Gram vector | 0.022779015372612 | [vectors](vectors.json) |
| Pool the charges and project common centers | 0.022714689858780 | [projected](projected.json) |
| Fit angular and radial coefficients jointly | 0.022671545777038 | [flexible](flexible.json) |
| Use distance-dependent diagonal terms | 0.022664149950053 | [sliced](sliced.json) |
| Enlarge the angular search | 0.022660121925135 | [pooled](pooled.json) |
| Add new degree 20 and 21 kernels | 0.022656669686977 | [rerun](rerun.json) |
| Refine the kernel selection and guard | 0.022648844545489 | [rerun2](rerun2.json) |
| Sum over complete triangles and add a free vector at each projection site | 0.022477587950648 | [universal](universal/claim.json) |

The last row has its own [proof](universal/criterion.md) and [verification guide](universal/README.md). For the preceding rows, read the argument in this order.

1. [Local three-point inequality and common-neighbor charges](common-neighbors.md)
2. [Mixed layers](layers.md) and [Gram vector shift](vector.md)
3. [Pooled prices and projection](projected.md)
4. [Bands for the product of adjacent squared lengths](bands.md)

### Replay

Start in the repository root with Python, python-flint, C11 and C++20 compilers. Use assertions. Extracting the pinned inputs is needed only once.

~~~sh
unzip -nq deliverables/replay-inputs.zip
sha256sum --quiet -c deliverables/INPUTS.sha256
cd followup/solo16
python -B check_mid.py rerun2.json
python -B cross_mid.py rerun2.json
~~~

The [primary replay](rerun2-primary.log) and [second implementation](rerun2-independent.log) use distinct polynomial and angular checks. They use the same mathematical reduction. The search data and optimization software are unnecessary for verification. The density proof here uses minimum center distance one, so a ball has radius one half.

### Discovery code

[exchange.py](exchange.py) searches projected Gram matrices by successively adding angular constraints. [refine_gram.py](refine_gram.py) improves sign margins before rational export, with a Cartesian search for peaks in [cartesian.py](cartesian.py). [fit_kernel.py](fit_kernel.py) refits the pair coefficients and [fit_layer.py](fit_layer.py) adds harmonic extensions. [make_pool.py](make_pool.py) combines candidate records. [fit_bands.py](fit_bands.py) extends [flex.py](flex.py) and [joint.py](joint.py) to optimize a radial function together with the angular coefficients and the prices. Floating-point results are proposals until both replays pass.
