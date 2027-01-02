# A low frequency obstruction to infinitesimal motion

[Seven-page draft](odd.pdf) · [LaTeX](odd.tex) · [Proof search](plan.md) · [Auxiliary checks](check.py)

The [preceding paper](../README.md) compares physical and spectral errors at high density with a 128-site extension hypothesis. **Four sites suffice for the squared-error comparison.** This proof also covers data of lower density in one direction. For a fixed positive lower bound on the center density,
$$
  Q=\int (1+|x|)^{-200}\operatorname{dist}(|x|^2,2\mathbb Z)^2\,d\eta(x)
             \ \le C\mathcal E,\qquad
  \mathcal E=\int \widehat f\,d(\widehat\eta-\rho\delta_0).
$$
Here $\eta$ is the mean count from a typical site, including that site, and $f$ is the normalized [band kernel](../../../../../../../../solo16/modular.pdf). Both errors control one another at or above the target density. This still leaves open what can happen when they are comparable. The stronger absolute-error result [by conditioning](../../finite/descend/lift/README.md) still uses higher order.

## Audit

* For a contradiction suppose $\mathcal E=o(Q)$. All estimates at marks use integrated mean squares. Each power of the squared-distance discrepancy beyond the first then costs little compared with $\sqrt Q$ in this norm, by the nonnegative [visible kernel](../../../../../../../visible/README.md). Equation (2.1) comes from the growth lemma before the final absorption in [the finite-range proof](../../finite/finite.pdf). The Fourier estimate uses the [spectral growth argument](../spectral.pdf). Even the exponential bound can be omitted for this direction.
* Lemma 4 identifies a pair of first-order fields transforming under the two generators of level two. In Lemma 5 the Wronskian is scalar of weight twenty. Its orders at the two cusps are too high. This kills the degree-one angular component of both fields. The argument is for formal moment data and uses one common Hilbert-space functional for the two fields.
* In Lemma 6 a frequency test near zero can be translated by the marked displacement at no first-order cost. The quadratic remainder disappears by shifting the squared vanishing multiplier. Its linear term is exactly the part killed by the Wronskian. The last proof uses the translation rule at both ends of a marked edge. It reads off the signed error of that very edge in mean square.
* The draft retains the failed covariance route in its research notes. The coefficient after modular inversion that first seemed negative is **+240**. The final proof does not use it, any limiting covariance, or any realizability assumption on an entire contact neighborhood.

Run `python3 -B check.py` with SymPy from this directory. The script reuses the symbolic Gaussian functions in the parent work. It checks signs and small identities only. Two passes of pdfLaTeX build the paper. Independent mathematical review is needed.
