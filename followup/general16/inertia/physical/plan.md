# Can we apply the fourth moment to the full intensity model?

31 December, 04:01 UTC. The [separation theorem](../thick/limits/README.md) applies without any spectral gaps, including through limits and mixtures, but has a forbiddingly large charge for low intensity outside certain bands. Attempt to get an effect on the entire sampled model for the [general bound](../../tapered/README.md). Local computations in scratch are exploratory. In this directory preserve promising tests and any new analytic reductions.

## Replacing the pointwise estimate by two truncations

Keep $F$ real with multiplier $w(s)$ supported near the first peak. Let $R$ be a signed radial kernel, $R_0=\widehat R(0)$ and $J=\mathcal T R - R_0$. Optimize its shape on the full difference interval. Use a multiplier in the frequency difference coming from an actual well-localized kernel in physical space. Seek
$$
 \|J\|_2=D,\qquad J\le C .
$$
We can bound $C$ by comparison with radial averages of translates of $(1-|x|^2/2)_+$ since these sum to at most one at any point in a packing. The same applies to the indicator of an open unit ball. The signed sum $R_0 M+\int J F^2$ has a Gram lower bound at the sites. Account for variation in the radius in that bound.

Find a bounded approximant of $F$ using the same translate test on one more periodized kernel and the actual spectral intensities. This gives
$\|F-F_1\|_2\le e_1$ for clipping at $\pm B_1$, even with a wide band.
Use two other approximants for a second, more aggressive, clipping into a narrower interval depending on distance to a site. Write $e_2$ for the bound on that $L^2$ clipping error and $B_2$ for the clip bound. Let $F_2$ be the resulting field. For a known comparison field $U$,
$$
 \int J F^2\le \int J U+D\big(\|F_2^2-U\|_2+
       (B_1+B_2)e_2+2B_1 e_1\big)+C e_1^2 .
$$
Indeed expand about $F_1$ and bound its product with the first error by Cauchy. The term $C e_1^2$ only has to pay for the square of a very small error. Vary the number of clips.

## Information on physical balls

On the disjoint unit balls let $p(r)$ be the mean of $F$ at radius $r$ from a site, averaged over sites and directions. It is an exact transform of the weighted intensity. On the full numerical model $\int_{\rm balls} p^2$ accounts for about 67 percent of $M$ by itself. Take $U=p^2$ on the balls and zero outside. The integral $\int J U$ is computed from intensities alone. Above the balls use the second clip bound times the square root of the remaining 33 percent of $M$. Inside, use a chord over the allowed interval $[l(r),u(r)]$ containing $p$, charging any term linear in $F_2-p$ only the $L^2$ error since the actual mean of $F-p$ is zero.

## Angular errors at all degrees

To bound angular sums of degree $d$ on the sites use the disjoint unit balls in a different way. Multiply the input wave coefficients by degree $j$ harmonics at the frequency directions. Orthogonally project the resulting field at each site onto degree $i$ inside the unit ball with the radial Bessel factor evaluated at a reference frequency. The zonal polynomial product $Z_i Z_j$ has nonnegative coefficients in every degree including $d$ if selected appropriately. Use $i=3$ or $4$ for high $d$, shifting by $j$ close to $d$. This changes the sampling constant from one growing very rapidly with $d$ to a bounded one (numerically around 500). Try simultaneous estimates for many $d$ with the same $j$.

The original angular polynomial grows too fast near the largest possible frequency difference. In numerical tests the size $D$ falls from 304 to around 6 with higher-degree polynomials fitted on the full spectrum. It is much harder to control $C$ simultaneously. Preliminary positive margins in models with free radial kernels dropped the cost of the different lengths. No conclusion yet.
