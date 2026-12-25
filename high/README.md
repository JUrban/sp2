# Unrestricted upper bounds in dimensions 49–96

The [48 bounds](BOUNDS.md) apply to the occupied volume fraction of any congruent ball packing in dimensions 49 through 96. Each new endpoint is strict. The comparisons use the [25 December certificates](../external/alexlegeartis_SpherePackings/research/two_shells_20261225/BOUNDS.md) and the [separate 51D proof](../external/alexlegeartis_SpherePackings/verifications/general51_jointp6_20261117/README.md). These are upper-bound improvements and leave the exact densities open.

## Compact-profile certificates

The angular kernel and periodic summation argument follow the [compact-profile proof](../external/alexlegeartis_SpherePackings/research/compact_profiles_20261212/PROOF.md) and its [two-shell extension](../external/alexlegeartis_SpherePackings/research/two_shells_20261225/PROOF.md). The principal changes are higher Laguerre degree, a new fit of the contact scale and, where specified, a refitted angular polynomial.

A common amplitude \(a>0\) can multiply all nonorigin feature vectors. This multiplies every cyclic triangle sum by \(a^2\), preserving its sign. Keeping the origin feature fixed multiplies the origin-to-neighbor term by \(a\) and the neighbor diagonal by \(a^2\). Thus the pair allowance per unit origin charge becomes
\[
  \frac{\tilde h(v)}{B}\bigl(2\alpha_i-\beta_i\tilde h(v)\bigr),
  \qquad \tilde h=ah.
\]
Here \(B=Q(1)\), and \((\alpha_i,\beta_i)\) is \((1,1)\) on the first shell or \((w_0,k^2)\) on the second. Its derivative on a profile segment of slope \(m\) is \(-2m\tilde h(\alpha_i-\beta_i\tilde h)/B\). The origin charge and the density formula are unchanged.

Each radial coefficient and scale is supplied as a rational. Replay uses exact polynomial arithmetic and certified root isolation for Fourier positivity and the entire physical tail. Arb intervals prove the inequalities over the support and give strict outward endpoints for density and center density. The checker verifies the kernel signs, including every triangle shape and scale. The discovery script uses a numerical LP to propose candidates.

The 49D, 50D and 72D fits introduce a long shell and optimize its coupling to the short shell. The angular search samples especially densely where the two long sides are almost equal and the shortest side is near contact. The final proof uses interval subdivision of both mixed triangle cases.

## Dimension 51

Use \(v=|x|^2/r_0^2\). The previous proof certifies a compact angular kernel with features \(H(v)=(u^6,u^{10},u^{14})^{\mathsf T}\), where \(u=\max(0,(19-13v)/6)\) for \(v\ge1\). Write \(c_j B_j\) for its rational harmonic blocks and \(q=\sum_j c_j\). The source kernel between two nonzero displacements at angle cosine \(t\) is \(q^{-2}\sum_j c_j G_j(t)H(v)^{\mathsf T}B_j H(v')\).

We multiply every nonorigin block by a positive weight \(W\). For the origin-to-nonorigin kernel we use \(q^{-1}y^{\mathsf T}H(v)\) with a rational vector \(y\). With \(c_0=1\), the choice
\[
  C=y^{\mathsf T}B_0^{-1}y/W
\]
makes the origin Schur complement zero and keeps the full kernel positive semidefinite. The cyclic triangle sum for distinct centers only uses nonorigin blocks and is multiplied by \(W\). Its sign follows from the original angular proof. The pair inequality becomes
\[
  e^{-s_0v/2}P(s_0v)
  \ \le\
  -\frac{2}{q} y^{\mathsf T}H(v)
  -\frac{W}{q^2}\sum_j c_j H(v)^{\mathsf T} B_j H(v).
\]
The right side is a polynomial on \([1,19/13]\) and vanishes beyond it. The verifier constructs that polynomial exactly and checks the compact interval with Arb. It proves Fourier positivity and the negative physical tail with root isolation. This permits a proof with zero annular count cost. Let \(F\) be the Fourier-side polynomial. The final density bound multiplies \((P(0)+C)/F(0)\) by \((s_0/8)^{51/2}/\Gamma(53/2)\).

The joint numerical fit uses the linear inequalities \(C \ge 2p^{\mathsf T}y-Wp^{\mathsf T}B_0p\) for trial vectors \(p\). Their supremum over \(p\) equals the Schur expression, as follows by completing the square. Replay computes the Schur expression directly from the final rational vector and weight.

## Replay

The local input is SpherePackings commit `2c4de71` in the `external` directory. Python needs `python-flint==0.9.0`, SymPy for the 51D angular replay, and assertions enabled. From the project root run

~~~sh
venv/bin/python high/verify.py --jobs 4
~~~

The 51D check replays the original six angular sign polynomials and the 53,227 leaves of the complete cyclic partition in a temporary directory. Numerical discovery additionally uses NumPy, SciPy and HiGHS. It writes candidate files to the specified output directory. The numbers printed by discovery are estimates.
