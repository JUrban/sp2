# A strict gap at every fixed radius

[Ten-page proof](fixed.pdf) · [LaTeX](fixed.tex) · [Plan](plan.md)

## Result

Fix $R>0$ arbitrarily large, let $L$ be Barnes–Wall with minimum distance two and covolume sixteen, and consider a real radial continuous integrable function $f$ with nonnegative Fourier transform, $\widehat f(0)>0$, and $f(x)\le0$ for $|x|\ge R$. Then

$$
 D_R=\inf_f\frac{\sum_{x\in L,\ |x|<R} f(x)}{\widehat f(0)}
 \ >\ \frac1{16}.
$$

The gap depends on $R$ and decays faster than any inverse power as $R$ grows. The lower bound is qualitative. The dual statement produces a nonnegative radial tempered measure with positive Fourier transform that has **exactly the rotation-averaged pair data of Barnes–Wall inside the ball** but has Fourier mass $D_R$ at zero. This measure satisfies necessary conditions only. There is no claim of realizability.

## What this tells us about a local inequality

The [motivating experiment](../edge/README.md) asks for a sharp weighted count on the first two shells. Even a perfect geometric bound on the local average of $f$ cannot yield the sharp density via a scalar Fourier comparison that uses only positivity in frequency and drops the remaining real-space tail by sign. This applies to every fixed number of shells. For a closed ball, just enlarge the radius slightly.

There is a second problem with trying to use the [two-shell modular function](../../solo16/annulus/twelve/twelve.pdf) pointwise including its entire tail. The finite set made of the first two shells, the center and just one sufficiently far point at a positive value of the function violates that pointwise inequality. The proof shows there are positive and negative values arbitrarily far out for every such comparison function. An average that uses relations between different centers can evade this counterexample.

This still allows localized volume proofs, comparisons using marked measures, or methods exploiting how local configurations constrain long-range pair statistics. The general upper density remains open.

## Checks worth doing independently

* In Section 2 verify the reciprocal shell representatives and the dilation $2^{1/4}$, which equalizes the squared-radius spacings at $\sqrt2$.
* Sections 3–5 adapt the localization and growth argument of [Kulikov, Nazarov and Sodin](https://arxiv.org/abs/2306.14013). Check especially the clamped interval constant $9/2>4$, the use of a convex function with linear continuation to justify every moment, and the gain in exponential decay after division by the squared sine.
* Section 6 needs compactness on annuli only. A sequence may lose mass at the origin in either variable. The final contradiction uses normalization before passing to the limit.
* Section 7 proves the dual by a positive extension argument. The local agreement in this theorem is for the rotational average. An orientation fixed in advance presents a different question.

This is an analytic proof draft. No computer certificate or external tables are required. The source compiles by two runs of `pdflatex fixed.tex`.
## Extensions

* [Fixed cutoffs for three-point bounds](ranges/README.md) checks the reduction for the truncated theorem of Cohn, de Laat and Salmon, our unrestricted estimates, and affine-in-density local bounds. The spacing criterion covers $D_4$, Coxeter–Todd and Barnes–Wall.
* [Centers and two sets of midpoints](midpoints/README.md) uses three measures and a matrix of radial functions. The span of the character columns on reciprocal shells and the location of extra double zeros in physical space rule out equality and approximation at a fixed cutoff.
