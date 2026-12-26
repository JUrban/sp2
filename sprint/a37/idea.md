# Using Hermite packet overlaps to avoid the absolute determinant barrier

Work in [the four-point coordinates](../a14/duplicate.md). Define
\[
 R=t|A|^2+D|G|^2/4,\qquad E=R+\ell(|B|^2+|G|^2/4).
\]
After coefficients are included the overlap has modulus \(D^{-m}e^{-mE}\). Replacing a Gaussian packet by each normalized Hermite packet of total degree \(k\) at the same center, frequency and width, and summing the resulting Gram matrices over all such packets, gives exactly the original complex Gram matrix multiplied entrywise by \(L_k^{(2m-1)}(2mR)\), with ordinary generalized Laguerre polynomials. This follows by the Mehler formula. In particular any absolutely convergent combination of these polynomials with nonnegative coefficients and coefficient at degree zero at least one gives a Gram matrix dominating the original in positive semidefinite order. Only **after** this step do we discard phases, so the resulting cost uses \(|P(R)|e^{-mE}\) for the Laguerre multiplier \(P\).

The short-region saddle for \(R\) is 1, but the long saddle is close to 2. A useful multiplier should have at most quadratic growth in its logarithm at 1, and exponential suppression beyond that point. One way to realize this with nonnegative Laguerre coefficients is the integral
\[
 P(R)=\frac{2\lambda m}{\pi(1-e^{-2m\lambda r^2})}
 \int_{|z|\le r} \exp m\{F(z,R)-2zw+\epsilon w^3\}\,dA(z),\quad
 w=\lambda\bar z,\qquad
 F(z,R)=-2\log(1-z)-2Rz/(1-z).
\]
Here \(0<r<1\) and \(\lambda,\epsilon>0\). Indeed expand the Laguerre generating function \(e^{mF}\) and the cubic exponential, then integrate in angle. Only degrees divisible by three remain, with positive coefficients and coefficient 1 at zero.

For a bound deform the disk in the holomorphic two-form integral in \((z,w)\) to \((z+u,\lambda\bar z+s)\) with real \(u,s\). The crossing cylinder over the edge of the disk is an exponentially small error for suitable parameters. The stationary equations are
\[
 u=3\epsilon s^2/2,\qquad s=\frac{1-u-R}{(1-u)^2}.
\]
In particular for small \(\epsilon\) the resulting multiplier has exponent roughly \(\epsilon(1-R)^3\). This is harmless for short overlaps by the usual Chernoff estimates and beneficial for long overlaps. Quantitative details are under development.
