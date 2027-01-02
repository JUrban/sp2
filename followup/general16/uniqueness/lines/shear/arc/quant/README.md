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
