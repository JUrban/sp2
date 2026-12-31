# Making the cost linear in measured intensities

31 December, 04:08 UTC. [Initial plan](plan.md) · [Normalization](../thick/limits/separation.pdf)

The decisive extra freedom is to use part of the site Gram sum to pay for variation **inside** the unit balls. This is cheaper than an additional Cauchy estimate based only on what the lower envelope allows. The comparison after clipping needs the full norm of the auxiliary field.

Use the reference $r$ and site mass $b$ as in the normalization paper. Put $\mathcal T f=r^{-1}\sum_{p\in X} f(x-p)$, let $m$ include zero, and let $F$ have coefficients $w(s_k)\bar a_k$ with $w$ supported away from zero in $[\ell,u]$. Set $M=\int F^2$. Fix a signed radial kernel $R$ in physical space. Write $R_0=\widehat R(0)$ and $J=\mathcal T R -R_0$. Use $C$ such that $J\le C$. We may take
$$D^2=\int_{[0,4u]} \widehat R(\sqrt{s})^2\,dm(s)+(1-2b)R_0^2$$
for pairing with $F^2$, but the clipped field need not be band limited. To use the shorter interval replace $J$ **only in the Cauchy pairing** with its low frequency part and account separately for the square of the residual. See the warning below.

Inside each unit ball let $p$ be any fixed nonnegative radial profile on the ball, extended by zero. Write $P_0=\sup p$, $\Pi=r\mathcal T p^2$ and $Z(r')=(A+2p(r'))^2$ on the unit ball. Write $Q=Z-A^2$ on the ball and zero outside. Clip $F$ first at $\pm B$ and then to $[-A,A+\sqrt{\Pi}]$ with $B\ge A+P_0$. Let $F_i$ be these two clipped fields, $e_i\ge\|F-F_i\|_2$. Then
$$
 \int J F^2\le\int J\Pi+\frac{D^2}{4\gamma}
 +\gamma\int(F_2^2-\Pi)^2+
 D\big(2B e_1+(B+A+P_0)e_2\big)+C e_1^2
$$
for $D=\|J\|_2$ and $\gamma>0$. Indeed the first residual square uses only the upper bound on $J$, while $F_1^2-F_2^2$ has norm at most $(B+A+P_0)e_2$ by nested intervals.

Inside a ball, $(F_2^2-p^2)^2\le Z(F-p)^2$ since clipping toward an interval containing $p$ is a contraction. Outside, $F_2^4\le A^2 F^2$. Therefore
$$
 \int(F_2^2-\Pi)^2\le A^2M+\int F^2 r\mathcal T Q
  -2r\int\widehat{Zp}\,w\,dm+rb\int_{\mathbb R^{16}}Zp^2 .
$$
Move the term with $Q$ to the left. The result is a Gram sum with kernel $R-\gamma r Q$. Its rank-one lower estimate uses the site first moment on the band. The remaining terms are linear, or made linear by Young's inequality for $D e_i$ and for the radial residual norms. In particular
$$
 \int J\Pi = r\int\widehat R\,\widehat{p^2}\,dm - rb R_0\widehat{p^2}(0).
$$

**First attempt and the problem with it.** The angular search used $D$ and this last integral on $[0,4u]$ only. For the proof we need the full $D$, or a controlled truncation of $J$ with new physical bound $C$. The high-frequency cost has not been tested yet. A natural way to keep the smaller $D$ is to take $J$ band limited by construction, smoothly extending the multiplier for squared frequencies just above $4u$. A large physical blowup is possible and must be checked. Another possibility is to subtract the high-frequency part of the squared profile with the original clipped fields, using the near-orthogonality of their errors. Check this issue before relying on any sampled margins.
**Resolution, 04:12 UTC.** Retest with the full $D$. This destroyed the initial numerical margins, since the free part of $\widehat R$ was large. Optimization with a larger Laguerre basis in the two spaces recovered positive sampled margins. These include all 716 low frequency nodes, an approximate high tail and the anticipated cost of two clipping errors. These numerical results still need sign, approximation and angular checks. Until then they have exploratory status.

### Verification strategy

Use $p=7384$ times a Taylor polynomial for the spherical mean on the first unit ball. Fix $r$ close to $.09484$. Work in squared frequencies through 32.4 with a Gaussian tail and a Cauchy bound for the high-frequency part of $\int J\Pi$. Use the actual smooth selector for the wave, equal to $\exp(-3(s-q))$ on the data in $[q-.08,q+.08]$ and zero out of this interval. In the angular calculation put $x=\sqrt{s/q}-1$, $|x|<.0183$. A univariate power series in $t$ gives the profile of $R-\gamma r Q$ at squared frequency $2q(1-t)$. Expand in Gegenbauer polynomials and then in normalized radial shifts. Bound the total degree tail by differentiating the physical square of a plane wave sum in a common scalar shift parameter, using disjoint-ball sampling on all derivatives at once. For the univariate approximation use the absolute power series with arguments $1+4(.0183)+2(.0183)^2$ to dominate all the expanded coefficients.

The angular sampling constant for degree $d$ can be improved by integrating the vector wave with coefficients $Y_j(k^\circ)$ in the disjoint unit balls at the sites. The kernel in frequency is now the transform of one unit ball times $Z_j$ of the angle. Project to degree $d$ at a reference frequency and use its positive coefficient from **all** the physical harmonics, via multiplication of the zonal polynomials. $j$ near $d$ works for high $d$. No gap in frequency is needed.
