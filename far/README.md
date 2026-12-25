# Unrestricted upper bounds beyond dimension 128

The [results table](BOUNDS.md) gives strict occupied-density upper bounds for arbitrary congruent ball packings. The [rational certificates](certificates/) and [strict endpoints](results.json) are replayable. The exact densities remain open.

## Construction and verification

The certificates use the compact cyclic kernel of the [97–128D sweep](../beyond/README.md). A rational Gegenbauer polynomial supplies the positive definite angular kernel. A convex piecewise affine profile supplies the compact radial factors. The proofs verify the angular signs and all cyclic triangle inequalities before applying periodic summation to arbitrary packings. [Compact-profile proof](../external/alexlegeartis_SpherePackings/research/compact_profiles_20261212/PROOF.md).

The new angular search constructs the Jacobi polynomials by an exact three-term recurrence. Approximate Jacobi roots identify candidate degrees. Exact expansion and coefficient checks determine which candidates are valid. Some fits use an angular linear program with a strict margin after row scaling. The search applies bounded numerical radial linear programming, and the proof reconstructs the physical and Fourier polynomials from rational Laguerre coefficients. It checks both infinite rays by certified root isolation and checks the compact pair inequalities with Arb intervals.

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
~~~

Pass the publisher's `dataminusone.txt` to `far/comparison.py` to regenerate the numerical column. Extraction checks the full-file SHA-256 from the supplied [source manifest](../external/alexlegeartis_SpherePackings/research/cohn_bootstrap_baseline_20261117/SOURCE_MANIFEST.json).
