# Unrestricted upper bounds beyond dimension 128

The [results table](BOUNDS.md) gives strict occupied-density upper bounds for arbitrary congruent ball packings in every dimension from 129 to 279. All 151 bounds improve the finite Cohn–Zhao comparison used here. Fifteen endpoints also lie below the corresponding archived numerical bootstrap targets. The [rational certificates](certificates/) and [strict endpoints](results.json) are replayable. The exact densities remain open.

## Construction and verification

The certificates use the compact cyclic kernel of the [97–128D sweep](../beyond/README.md). A rational Gegenbauer polynomial supplies the positive definite angular kernel. A convex piecewise affine profile supplies the compact radial factors. The proofs verify the angular signs and all cyclic triangle inequalities before applying periodic summation to arbitrary packings. [Compact-profile proof](../external/alexlegeartis_SpherePackings/research/compact_profiles_20261212/PROOF.md).

The new angular search constructs the Jacobi polynomials by an exact three-term recurrence. Approximate Jacobi roots identify candidate degrees. Exact expansion and coefficient checks determine which candidates are valid. Some fits use an angular linear program with a strict margin after row scaling. The search applies bounded numerical radial linear programming, and the proof reconstructs the physical and Fourier polynomials from rational Laguerre coefficients. It proves each infinite ray by an exact shifted tail and a compact Bernstein subdivision. The compact pair inequalities use Arb intervals.

At higher dimensions, the radial fit treats the physical origin moment \(p=P(0)\) as a variable while fixing \(H(0)=1\). These equations determine the first two Laguerre coefficients exactly
\[
z_0=(p+1)/2-\sum_{\substack{j\ge2\\j\ {\rm even}}}z_j,\qquad
z_1=(p-1)/2-\sum_{\substack{j\ge3\\j\ {\rm odd}}}z_j.
\]
The objective now uses the two small positive variables \(p\) and \(C\) directly. A pivoted QR decomposition chooses interpolation rows for the remaining coordinates. The search inverts that coordinate change over the rationals, rounds the resulting coefficients to a common dyadic grid, and recovers \(z_0,z_1\) from the two exact origin equations. Replay checks the resulting certificate with the same inequalities as the earlier fits.

Some certificates choose a rational amplitude \(a>0\) for \(h(v)=a e^{-\phi(v-1)}\) on its support. The rooted kernel remains positive semidefinite by scaling all its non-origin features by \(a\). The amplitude cancels in the cyclic inequality and enters the pair allowance as \(h(2-h)/B\). The triangle verifier encloses the angular polynomial through Taylor expansions about dyadic points and reuses an expansion whenever the same point is selected again.

Some certificates are obtained by restricting higher-dimensional certificates to a plane. The restriction preserves the physical polynomial and re-expands it in the target Laguerre basis. It re-expands the angular polynomial in the target Gegenbauer basis, checks that the coefficients are nonnegative, and divides both the angular polynomial and the charge by the new constant coefficient. This preserves the non-origin kernel values. The restricted certificate is then replayed independently in the target dimension.

An [exponential-profile criterion](profile-criterion.md) gives a sufficient triangle condition based on a logarithmic derivative. It identifies an angular construction for all dimensions and an analytic route for testing longer supports. The finite certificates here still check every triangle with interval subdivision.

## Comparisons

The Cohn–Zhao column uses Proposition 2.1 with the Kabatiansky–Levenshtein code bound. Replay computes the finite-dimensional degree minimum using certified Gegenbauer root enclosures. Every new endpoint lies below that evaluated classical bound. This comparison does not establish that the new endpoint is lower than every published bound for the dimension. [Cohn and Zhao, Appendix A](https://arxiv.org/pdf/1212.5966#page=25).

The bootstrap column gives numerical targets from the highest available truncation order in the checksum-verified primary dataset. Each gap is converted to occupied-density units using the formula in the [97–128D sweep](../beyond/README.md#comparisons). A signed percentage compares a certified endpoint to that numerical target. Dimensions without an archive entry have no numerical comparison in the table. [Afkhami-Jeddi et al., §2.3](https://arxiv.org/pdf/2006.02560) · [MIT dataset](https://hdl.handle.net/1721.1/125646).

## Replay

The local dependency is SpherePackings commit `2c4de71` in `external/`. Run with Python assertions enabled and `python-flint==0.9.0`.

~~~sh
venv/bin/python far/certify.py --jobs 4
~~~

Numerical discovery additionally needs NumPy, SciPy and HiGHS. It writes unverified candidates.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  venv/bin/python far/discovery.py 129 140 150 160 \
    --analytic --out scratch/far-discovery --jobs 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  venv/bin/python far/discovery.py 176 192 208 224 240 \
    --analytic --interpolate --out scratch/far-high-discovery --jobs 4
~~~

Pass the publisher's `dataminusone.txt` to `far/comparison.py` to regenerate the numerical column. Extraction checks the full-file SHA-256 from the supplied [source manifest](../external/alexlegeartis_SpherePackings/research/cohn_bootstrap_baseline_20261117/SOURCE_MANIFEST.json).
