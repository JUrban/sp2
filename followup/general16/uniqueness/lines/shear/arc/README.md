# A first variation without a displacement field

[Ten-page proof](variation.pdf) · [LaTeX](variation.tex) · [Plan](plan.md) · [Gaussian test](arc_check.py) · [Output](arc_check.log)

Consider a sequence of stationary packings in dimension sixteen, or merely stationary moment measures satisfying the two types of fourth-order positivity in Section 2. Let $D$ be the [contact-line defect](../../README.md), a linear combination of the near-contact deficit and the mean total absolute errors in the squared distances to neighbors through radius five. Let $D$ tend to zero through positive values. Suppose density is at least $(1-O(D))/16$ and on every bounded ball the sum per center of **squared** errors is $o(D)$.

* On every fixed shell the first-order signed change in the mean squared length is the same fractional change as on contacts. See Theorem 1 for the normalization using the shell sizes. This includes uniform dilation. There is no assumed global correspondence to a packing or deformation field.
* At density at least $1/16$, the fractional rate must vanish. The positive and negative errors on each shell have to cancel to $o(D)$, even for these formal moment laws. Corollary 2 gives a finite-radius inequality and a conditional sharp bound when the errors are sufficiently small and are unbalanced by a fixed fraction. All radii and tolerances there are existential.
* Neither the need to be near even distances nor the balance issue is removed. This does not improve the unconditional numerical bound. The [earlier support argument](../../../../cone/README.md) for actual configurations achieves a stronger cutoff. The new results concern what is forced already by a fixed moment level and include averaged error estimates.

## Where the proof needs checking

1. **Section 3.** A positive moment matrix on pairs controls a linear field sampled at two marks. Both indicator counts are idempotent on sets of diameter less than two. The last step is Sobolev evaluation in a conditional Hilbert space. Lemma 4 gives explicit Gaussian integrals for every angular degree needed. The odd degrees use the central minus sign in the modular group.
2. **Section 4.** A missing opposite costs $O(D)$ at every fixed radius. The mean square of the bend is $o(D)$ by polarization against the contact tensor. In averaging the angular error with one extra point, split that count into its reference value and a centered count before applying Cauchy. These steps never use more than four points.
3. **Sections 5–6.** The signed error on one edge of a triangle inherits frequency support in the sum of the two dual variables. Its projections in degrees zero and two are also determined in terms of the one-edge error. Test near zero in one frequency. This determines first the possible Laplacian there, then the order of the distribution on every other sphere. The final identification uses the [mixed sampling theorem](../../../../defect/interpolate/full/README.md).
4. **Section 7.** Differentiate on an actual uniformly expanded lattice to fix the sign and factor of eight. Check the use of [the reversed kernel](../../../../defect/interpolate/full/even/quad/reverse/README.md) to identify the near-contact deficit.

The proof is analytic. Independent review is needed, including on the preceding drafts. For a numerical check of the arcs run `python3 -B arc_check.py` with mpmath. This integrates the Gaussian transform directly before changing paths. The test only checks six sample cases. Rebuild the draft with two runs of pdfLaTeX.

See also [the quantitative estimates](quant/README.md) for all-range bounds on missing and bent opposites.
