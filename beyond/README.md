# Unrestricted upper bounds in dimensions 97–128

The [table](BOUNDS.md) gives strict upper bounds on the occupied fraction of space for arbitrary congruent ball packings. The underlying [rational inputs](certificates/) and [strict endpoints](results.json) are replayable. The exact packing densities remain open.

## Constructing the angular kernel

Let \(n\) be the dimension of the packing, \(a=(n-3)/2\), and \(s=1/2\). For each tested degree \(k\) we use the exact rational Jacobi polynomials
\[
  p_j=P_j^{(a+1,a+\varepsilon)},\qquad \varepsilon\in\{0,1\}.
\]
The Levenshtein candidate is proportional to
\[
  (1+t)^\varepsilon (t-s)
  \left(\frac{p_k(t)p_{k-1}(s)-p_{k-1}(t)p_k(s)}{t-s}\right)^2 .
\]
The numerator vanishes at \(s\), so the division is exact. We expand the result in normalized \(n\)-dimensional Gegenbauer polynomials and keep candidates with nonnegative coefficients and positive constant coefficient. Decreasing the constant coefficient by one part in \(10^4\) gives strict negativity on \([-1,1/2]\), and a common factor then normalizes that coefficient to 1. This produces the starting angular profiles for the high-dimensional sweep. In dimensions where continuation of the earlier optimized 96D profile gave a better candidate, the complete rational profile is included in the certificate. [Levenshtein polynomials and their Jacobi representation](https://arxiv.org/pdf/2001.00185#page=24).

The proof uses the compact cyclic kernel with a convex piecewise affine profile \(\phi\). It checks the signs of the Gegenbauer polynomial \(Q\), convexity of \(\phi\), and the cyclic inequality for every triangle shape and scale. The positive definite angular kernel follows from the addition theorem. [Compact-profile proof](../external/alexlegeartis_SpherePackings/research/compact_profiles_20261212/PROOF.md).

The refined angular search perturbs the normalized Gegenbauer coefficients by linear programming. A small negative constant shift and an exact positive multiple of \(t^{2m}(t-1/2)\) can remove positive maxima caused by sampling and rounding. Each repair preserves nonnegative Gegenbauer coefficients, and replay checks the resulting strict signs and triangle inequalities over their continuous domains.

## Radial proof

The physical and Fourier polynomials \(P,H\) use the normalized Laguerre basis. The basis coefficient in degree \(j\) acquires the factor \((-1)^j\) on the Fourier side. Write \(s_0=2\pi r_0^2\) for the radial argument at separation \(r_0\), \(v=|x|^2/r_0^2\), \(B=Q(1)\), and \(h(v)=e^{-\phi(v-1)}\) within the compact support. Exact polynomial arithmetic and certified root isolation prove Fourier positivity and the negative physical tail. Arb intervals prove the residual inequality on every closed profile piece
\[
   e^{-s_0 v/2}P(s_0v)\le \frac{C}{B}h(v)(2-h(v)).
\]
Adding the positive rooted kernel sum to Poisson summation controls the periodic center density. Periodic approximation extends the conclusion to all packings. The bound proved in dimension \(n\) is
\[
   \Delta_n\le \frac{P(0)+C}{H(0)}
       \frac{(s_0/8)^{n/2}}{\Gamma(1+n/2)} .
\]
Both the occupied and center density endpoints are rounded strictly outward. No spherical-code counts enter the proof. [Periodic summation and approximation](../external/alexlegeartis_SpherePackings/research/compact_profiles_20261212/PROOF.md#4-summation).

## Comparisons

The Cohn–Zhao column uses Proposition 2.1 with the Kabatiansky–Levenshtein code bound, as calculated in Appendix A of their paper. We recompute its finite-dimensional degree minimum using certified Gegenbauer root enclosures. The verification checks that every new endpoint lies below that literature bound. [Cohn and Zhao, Appendix A](https://arxiv.org/pdf/1212.5966#page=25).

At 108D and 120D the new bounds also lie below the explicit entries of Sardari and Zargar's Table 1, respectively \(2.480\times10^{-16}\) and \(2.626\times10^{-18}\). The supplied SpherePackings certificate table ends at dimension 96. The comparisons here cover the cited finite-dimensional bounds and do not claim priority over every possible finite-dimensional construction of an auxiliary function. [Sardari and Zargar, Table 1](https://arxiv.org/pdf/2001.00185#page=6).

The separate bootstrap column uses the first gap at the highest supplied order for each of the 32 dimensions in the checksum-verified primary dataset. Its numbers are numerical comparison targets. The conversion from a first gap \(g\) to occupied density is \((\pi g/2)^{n/2}/\Gamma(1+n/2)\). The underlying same-radius lift to Cohn–Elkies remains conjectural in general. The numerical column therefore records distance from an estimate and gives no proof of an improvement over a prior certified bound. [Afkhami-Jeddi et al., §2.3](https://arxiv.org/pdf/2006.02560) · [MIT dataset](https://hdl.handle.net/1721.1/125646).

## Replay

The local dependency is SpherePackings commit `2c4de71` in `external/`. Run with Python assertions enabled and `python-flint==0.9.0`.

~~~sh
venv/bin/python beyond/verify.py --jobs 4
~~~

Numerical discovery additionally needs NumPy, SciPy and HiGHS. It uses bounded simplex variables to regularize the radial fit. Only the exact certificate replay establishes an upper bound.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  venv/bin/python beyond/search.py 97 100 112 128 --angular-weight 1 \
    --out scratch/beyond-discovery --jobs 4
~~~

To regenerate the numerical column, obtain the publisher's `dataminusone.txt` from the linked MIT dataset and pass its location to `beyond/comparators.py`. The extraction checks the full-file SHA-256 recorded in the supplied [source manifest](../external/alexlegeartis_SpherePackings/research/cohn_bootstrap_baseline_20261117/SOURCE_MANIFEST.json).
