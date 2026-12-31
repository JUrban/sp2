# Replacing the global mean by a local Gaussian average

[Ten-page proof](../onepair.pdf) · [LaTeX](../onepair.tex) · [First test](../genuine/README.md) · [Exact pair](../../thick/pair/README.md)

**Reason for the change.** A tiny amount of intensity near frequency zero breaks the first polynomial comparison and can even make the original fourth moment inequality hold. Subtract a local mean in the three approximating fields. This changes their multipliers by Gaussian terms. A separate constant in the clipping estimate keeps the angular expansion unchanged.

At separation two, at every location in every packing of unit balls,

$$
    (64\pi)^{-8}\sum_{p\in X} e^{-|x-p|^2/64}<.1097 .
$$

This comes from a degree 43 radial polynomial, a lower bound on its transform by a Gaussian and a Cauchy–Schwarz argument with positive Gaussian weights. The only other geometric input to this estimate is the separation. See [check](gauss.py), [coefficients](frame.json) and Lemma 3 of the paper.

**The revised bound.** With the same normalization as in the [first test](../genuine/README.md), for all periodic packings and in the limits specified in the paper,

$$
 \int e^{-\pi^2s/2}P_2(s)\,d\beta(s)
 \le .09487804109699087\cdot58557000 .
$$

The [polynomial](polynomial.json) has degree 207. On the first family of exact positive Fourier pairs, it still rules out every member after replacing the intensity at $0\le s\le.0001$ by any nonnegative measure of mass at most $7\cdot10^{-7}$. The wave estimate itself allows $10^{-6}$. The comparison at zero has changed from about $-7.50\cdot10^{15}$ to $-1.72\cdot10^{10}$. Sensitivity to other changes can remain high.

**What still escapes.** [Moving the extra mass to .02](other.py) gives a different positive Fourier pair at number density .09484 satisfying both polynomial bounds. With the kernels fixed it passes the two wave comparisons even when choosing the two wave amplitudes and the angular tangent optimally. This covers discarding all the other angular costs, the mixed error terms and the second clipping error. See the [numerical enclosures](other.log) and Section 5 for the scope of this obstruction. The pair is an example of a relaxation. No packing realization follows.

**Checking.** From the parent directory run

    bash verify_pairs.sh

This calls the [Gaussian calculation](gauss.py), [new physical estimates and wave score](shifted.py), [comparison on all squared frequencies](stable.py), [direct spectral evaluation](direct.py), [evaluation using both balls](values.py) and [second perturbation](other.py), along with the first test and the underlying pair checks. Use Python with assertions and python-flint 0.9.0.
