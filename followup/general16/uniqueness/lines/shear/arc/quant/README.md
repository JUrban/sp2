# Quantitative estimates for signed shell changes

This continues the [first-variation argument](../README.md). [Original plan](plan.md). All papers here are solo research drafts pending independent review. The unrestricted optimality problem is open.

## Missing opposites

[Quantitative opposition at four-point level](opposition.pdf) · [TeX](opposition.tex). For a stationary packing of minimum distance two in dimension sixteen the mean per site of
$$
 \sum_{x\ {\rm neighbor}}(1+|x|)^{-m}
             \min(1,\operatorname{dist}(-x,\text{packing relative to the site})^2)
$$
is at most a constant times $H$, the mean squared error in even squared distances with weight $(1+|x|)^{-k}$ plus the nonnegative Fourier error in the modular pair bound. One may take any $k>16$ and $m=\max(98,k+22)$. The theorem also controls formal moment data through order four, using a count of opposite pairs within $1/4$. Corollary 2 gives the estimate for all odd Schwartz fields sampled at one and two marks.

Read Sections 3–5 for the growth in radius. Reflection at the root acts by a word of length four in a pair of quadratic phase operators. Using this word directly on far-away Gaussian probes costs far too much in the Fourier estimate. Instead move a probe in steps of twice a short vector. A commutator implements the step. The projection cone of [the contact-line argument](../../../README.md) ensures progress at most roots in a mean-square sense. To use it at degree four, expand just one factor of the square and mark its site, then use a positive bandlimited majorant in Lemma 6. Section 6 transfers the Gaussian estimate to a count of failures of opposition at all scales simultaneously.

Rebuild the PDF with two passes of pdfLaTeX. Run `python3 -B phase_check.py` with SymPy for auxiliary checks of the phase and cone computations. No numerical certificate is used.

## Exponential estimates

[Exponential estimates for mixed Fourier interpolation](tails.pdf) · [TeX](tails.tex). The proof takes the [mixed sampling construction](../../../../../defect/interpolate/full/even/indexshell.pdf) as input. For the physical columns the weighted Fourier growth costs $\exp(\pi\sqrt{2n})$ and for the reciprocal ones $\exp(2\pi\sqrt n)$, up to polynomials, with weight $\exp(2\pi r)$. Check both the straight integral near a moving pole and the correction terms. In particular every nonzero correction has height at least four times the height in the inverted variable. The even upper-right entry of the modular matrix gives the factor four, and zero entries contribute no residue.

## The quadratic comparison

[A quadratic estimate for the density of sphere packings in dimension sixteen](quadratic.pdf) · [TeX](quadratic.tex). Write $d(x)$ for the squared length minus the nearest even integer, and let $\eta$ be the mean site count from a typical site. Fix any $k>16$. For every stationary packing of minimum distance two with center density $\rho\ge1/16$, put $Q=\int d(x)^2(1+|x|)^{-k}\,d\eta(x)$. Then

$$
    16\rho-1+\mathcal E+\int_{4\le|x|^2<5}(|x|^2-4)\,d\eta(x)
                      \le C_k Q .
$$

Here $\mathcal E$ is the nonnegative Fourier error for the band function. The change in the population of each fixed shell, and its total signed shift, are also bounded by a constant depending on $k$ and the shell times $Q$. For lower densities add the density deficit to $Q$. These results use only formal moment data through order four, without assuming that rounding the Gram matrices is possible. The final corollary gives a surface term for arbitrary finite pieces with $k>17$.

### Suggested audit

1. **Section 3** repeats the triangle cancellation from the first-variation paper with uniform constants. The squared bend uses the short tensor at one extra point. A second use of the bound with a majorant allows the bend in a longer triangle with a free vertex. There are never more than four sites. The product cost is $Q^{1/4}(Q+\mathcal E)^{3/4}$, sufficient for absorption.
2. **Section 4** localizes the sum frequency by reanchoring. Keep nine derivatives in the mark parameter and use enough extra derivatives to integrate by parts. The reciprocal columns in dimensions sixteen and twenty estimate the two low angular orders, with a square root cost growing like $\exp(\pi r)$ up to polynomial factors.
3. **Section 5** leaves only uniform dilation at frequency zero. The quadratic multiplier for other shells uses just degrees zero and two. The exponential margins permit summation over the full space.
4. **Section 6** fixes the amount of dilation by the contact stretch and its cost by differentiating Poisson summation. The coefficient is eight on the squared dilation parameter. Young's inequality absorbs the spectral error. Test the sign on a uniformly dilated Barnes–Wall lattice.

The constants are finite and unevaluated. This is a global estimate of error terms. In particular a hypothetical excess proportional to the frequency of substantial defects is compatible with every estimate here. No new unconditional numerical upper bound follows. None of these proofs has received outside review yet.

**Stronger range conclusion.** [The finite-range paper](finite/README.md) shows that in the main estimate one can replace the whole weighted error by its integral on some fixed ball.

**Range estimates in both variables.** [The spectral argument](spectral/README.md) controls every radial Schwartz test, with polynomial dependence on the radius for individual shells. [The low frequency proof](spectral/odd/README.md) shows that the physical squared error is bounded by a constant times the Fourier error, using four-point data alone.
