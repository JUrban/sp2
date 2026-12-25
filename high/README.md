# Unrestricted upper bounds in dimensions 49–96

The results here apply to the occupied volume fraction of any congruent ball packing in the indicated Euclidean dimension. Each endpoint in [results.json](results.json) is a strict upper bound. The comparison uses the [25 December certificates](../external/alexlegeartis_SpherePackings/research/two_shells_20261225/BOUNDS.md) and the [separate 51D proof](../external/alexlegeartis_SpherePackings/verifications/general51_jointp6_20261117/README.md). These are upper-bound improvements and leave the exact densities open.

## Method

The angular kernel and periodic summation argument follow the [compact-profile proof](../external/alexlegeartis_SpherePackings/research/compact_profiles_20261212/PROOF.md) and its [two-shell extension](../external/alexlegeartis_SpherePackings/research/two_shells_20261225/PROOF.md). The principal changes are higher Laguerre degree, a new fit of the contact scale and, where specified, a refitted angular polynomial.

A common amplitude (a>0) can multiply all nonorigin feature vectors. This multiplies every cyclic triangle sum by (a^2), preserving its sign. Keeping the origin feature fixed multiplies the origin-to-neighbor term by (a) and the neighbor diagonal by (a^2). Thus the pair allowance per unit origin charge becomes
[
  rac{	ilde h(v)}{B}igl(2alpha_i-eta_i	ilde h(v)igr),
  qquad 	ilde h=ah.
]
Here (B=Q(1)), and ((alpha_i,eta_i)) is ((1,1)) on the first shell or ((w_0,k^2)) on the second. Its derivative on a profile segment of slope (m) is (-2m	ilde h(alpha_i-eta_i	ilde h)/B). The origin charge and the density formula are unchanged.

Each radial coefficient and scale is supplied as a rational. Replay uses exact polynomial arithmetic and certified root isolation for Fourier positivity and the entire physical tail. Arb intervals prove the inequalities over the support and give strict outward endpoints for density and center density. The checker verifies the kernel signs, including every triangle shape and scale. The discovery script uses a numerical LP to propose candidates.

## Replay

The local input is SpherePackings commit `2c4de71` in the `external` directory. Python needs `python-flint==0.9.0` and assertions enabled. From the project root run

```sh
venv/bin/python high/verify.py --jobs 4
```

Numerical discovery additionally uses NumPy, SciPy and HiGHS. It writes candidate files to the specified output directory. The numbers printed by discovery are estimates.
