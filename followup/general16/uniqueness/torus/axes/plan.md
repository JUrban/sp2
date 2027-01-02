# Numerical priority · a four-site test coupling neighborhoods

One contact sphere already has an [all-degree obstruction](../../../angular/four/circle/README.md) at 5000 directions. The unrestricted [pair-square problem](../mesh/README.md) involves pairs in different neighborhoods. Previous searches with [scalar midpoints](../../../midpoint/README.md) gave little. Keep the **directions** of the two edges. Use exact contacts first for a cheap test and then try positive-width intervals.

## Orientation without a spatial axis

For minimum distance two write $\rho$ for centers per unit volume and $m$ for mean degree in exact contacts. Take every unordered contact, locate it at its midpoint, and retain its axis $u$ up to sign. Write $t$ for squared distance of midpoints and $a$ for product of directions. Choose
$$
 C(t,a)=\sum_{\ell\ge0,\ \ell\ {\rm even}} C_\ell(t)P^{16}_\ell(a)
$$
with all radial Fourier transforms nonnegative and Gegenbauer polynomials normalized at one. Then the energy summed over ordered pairs of unordered contacts and divided by the number of centers is at least $\rho m^2\widehat C_0(0)/4$. This is an unmarked square of quadratic counts. For disjoint contacts the four endpoint constraints imply $t\ge2+2|a|$ by averaging opposite pairs. Impose $C\le0$ there. For two contacts at one endpoint we have $a\le1/2$ and $t=2-2a$ with both vectors pointing outwards. Require $C(2-2a,a)\le H(a)$ with all Gegenbauer coefficients $h_i\le0$, including the constant. This gives
$$
  (\rho\widehat C_0(0)/4-h_0)m\le C(0,1)/2-H(1)
$$
by the affine and harmonic squares in a single star. The self term uses $m/2$ edges per center. For $m=0$ the displayed bound is trivial.

At $C=0$ this gives the ordinary spherical two-point bound. Compare at the target, the six-site obstruction, and the current upper bound. Samples of the sign constraints are diagnostics only. If the fit matters, enforce continuous signs with interval or exact algebra. A positive-width version needs $t\ge4-r-s+2\sqrt{rs}|a|$ with $r,s$ squared half-lengths, and $t=r+s-2\sqrt{rs}a$ when sharing. A stronger kernel uses projections of both directions on the displacement. Include center and mixed terms for density.

Keeping interactions pointwise nonpositive beyond a cutoff permits a fixed-radius obstruction for scalar fields. Neither lack of improvement nor numerical agreement in this small subspace can decide the full problem.
