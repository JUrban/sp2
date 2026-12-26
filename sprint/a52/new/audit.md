# Audit of the radial Laplace packet at ratio 2.033

I found no gap in [a37/improve](../../a37/improve/README.md) or [the positivity proof](../../a37/improve/positivity.md) at commit d4c19c6. I reran all six Arb scripts including the two-sided transfer and gain calculations. For the detour I used the corrected logarithmic remainder at c8cd811, also detailed in [the application note](README.md#detour-at-the-new-slope). It keeps the curvature cost below $.009$. I also made an independent directed check from the rational inputs, described below. The [wider contour](README.md) is a separate application with several changes to the estimates.

The source theorem applies for all integers $n=2m\ge 2\cdot10^{12}$, either parity, with the scaled squared gap $.6366$, $M\ge1$ and the real Gaussian norm hypothesis at **all** real widths. It gives
$$
 [2(\sigma-\Im z)]^{m/2}\|A_z\|_{2\to2}\le60M,\qquad
 .99\le\sigma=|z|\le1.01,\quad
 D=\Im z/\Re z\ge2.033+1.48(1-\sigma)_+
$$
in the first quadrant. The 35 nonclassical cap estimates matter here. Neither a classical-only result at this ratio nor an extension outside this annulus follows from my checks.

## Density and positivity

For $N=dm$, $d=1.999999$, it is important to round up **after** multiplying each corrected coefficient by $N$. The integer powers in the product and $2\sum N_j<.99N$ give a finite gamma combination with strictly positive shapes, even when $N$ is nonintegral. Each term has Laplace transform $(1+a/d)^{-(N-k)}$ under the convention $e^{-mat}$. All terms are absolutely integrable after weighting by a fixed real part $\Re a>-d$. Their transforms are integrable on the corresponding line since the smallest shape exceeds $.01N$. Thus ordinary Fourier inversion applies at every positive radius.

The first coefficient equation holds exactly before rounding. [spec.py](spec.py) computes the correction as a rational before converting to intervals. The rounded derivative error at $r=1/2$ is bounded by the sum of absolute logarithmic derivatives divided by $N$, below $430/N$. The center has $J(1/2)=0$. Under $J''>1/2$, the minimum over this region is thus at least $-(430/N)^2$. Away from it, [positive.py](positive.py) directly works in $r$ with centered Taylor estimates, checking 41 cells through $r=6$, after which each factor is at least one.

For $p=r/(r-a-ib)$ one has
$$
 \frac{|Q(r(1+iu))|^2}{Q(r)^2}
 =|1+iup|^2 |1+iu\bar p|^2
 =1+2u^2\Re p^2+u^4|p|^4.
$$
After multiplication by $(1-s)^2$, $s=u^2/(1+u^2)$, this becomes the stated $q$. Its quadratic coefficient is $|1-p^2|^2$, hence nonnegative. At any positive tangent point $z$ one has $\log q\le\log z+q/z-1$. Thus the choice of a small positive $z$ in a cell containing a zero is valid, including the zero by a limit. The real coefficient of $\log(1-s)$ is positive and its tangent gives an affine upper bound. Summing the terms and bounding the $x$ derivatives of their nonconstant coefficients gives precisely the convex quadratic in the source verifier. The lower endpoint $s=0$ has to be handled exactly since equality holds there. Choosing the tangent at $1$ in every term makes its constant coefficient exactly zero.

My independent check uses $x=r/(1+r)$, $p=x/(x-\zeta(1-x))$, $\zeta=a+ib$. It differentiates via $p'=-\zeta/(x-\zeta(1-x))^2$. Writing $y=x-a(1-x)$, $z=b^2(1-x)^2$ and $w=y^2+z$ gives
$$
 \begin{aligned}
 (2\Re p^2)'&=-4x[a y(y^2-3z)-b^2(1-x)(3y^2-z)]/w^3,\\
 (|p|^4)'&=4(x/w)^3(-ay+b^2(1-x)).
 \end{aligned}
$$
The angular check takes the maximum of the two endpoint bounds for the absolute derivative combination over $s$. For fixed $x$ this is sufficient by convexity of the modulus of an affine function. A positive point enclosure suffices for every logarithmic tangent. The bisection choice is immaterial. The integer check passes in 10393 angular cells and 219 curvature cells with the enlarged rounding intervals.

At the real saddle, the expansion of each linear root factor gives the contribution $+\nu p^2$ to the second derivative of $f$. The denominator contributes $-1$, giving $-\beta$ as stated. The third derivative is bounded via $|1+iup|\ge1-152|u|$. On the source range the error in the scaled exponent is bounded by both $5000|v|^3/(6\sqrt N)$ and $5000\cdot100v^2/(6\sqrt N)$. This uses both independent comparisons in the curvature check. One comparison controls the phase on $|v|\le10$, the other the modulus throughout $|u|\le100/\sqrt N$. The two outer absolute tails require the factor $\sqrt\beta\le\sqrt{500}$ when returning to $x=\sqrt N\,u$. The checks include it. Two times $.6$ less the three errors of $.001$ is enough for the asserted $.008/\sqrt N$ integral. The restored factor $s^{1-N}e^{Ns}$ for $s=2rt$ has minimum at $1-1/N$ and exceeds $e^{N-1}$. Stirling's bound therefore gives the gamma minorant $.001$.

The mass is one at $a=0$. The pointwise lower bound makes the reciprocal integral finite. In fact the leftover rate after dividing the squared radius law by the gamma minorant is $(2-d)m>0$. The quotient is exactly the gamma expression in the theorem before the Stirling upper bound, as in [the earlier density calculation](../product/README.md#spectral-density-and-fourier-contours).

## Fourier bound and residuals

The Fourier identity is ordinary Gaussian transformation followed by polar coordinates. The measure on $R$ contributing to the transform is $m^mR^{m-1}\,dR/\Gamma(m)$. The inverse has the extra factor $m$ in the frequency integral. On the compact interval this leaves a prefactor at most
$$
 \frac{3\sqrt m}{2\pi}\,6\cdot12(1+1/(m-1))<40\sqrt m.
$$
On the infinite interval use $w=(1+iy)/R$ and $|w|^{-m}=R^m(1+y^2)^{-m/2}$. The powers of $R$ cancel, including the $1/R$ from the line element. The replacement $\mathcal M(6c/(1+y^2))$ uses positivity twice, first for the complex modulus and then for monotonicity on the real axis. The tail integral beyond $4$ costs at most $8\cdot4^{-m}/(m-1)$ and $1/4<.28$. This proves both inverse estimates with their stated prefactors.

Each root gives $W=\lambda/(a-1/2-ib)$ or its conjugate, $\lambda=c/(2d)$, since the argument of $Q$ is $1/2+\lambda/w$. The normalization removes the constant terms, leaving the coefficient $(d-1)-2d\sum\nu$ at $\log|w|$. [fourier.py](fourier.py) takes an independent centered Taylor bound on each vertical. For a term $t\log|w-W|$ the contribution to the second derivative bound is $|t|/\min|w-W|^2$. At a nearby root with positive coefficient I use the supremum distance directly. This checks all 14 lines and the scaled infinite tail. The source chord error $s^2/8$ times the same derivative bound is valid as well.

[cap.py](cap.py) checks the source cap data by integer arithmetic with the direct gap $.6366$, including the two-row cases. The spectral margins before subtracting $10^{-9}$ exceed $8.7594\cdot10^{-8}$ on the classical grid and $1.4513\cdot10^{-6}$ on the others. The entropy margins exceed $1.2376\cdot10^{-6}$ and $1.5679\cdot10^{-8}$ respectively. The trace, dimension and uniform-center steps of [my previous review](../product/README.md#finite-caps) apply for one, two or three rows with the same dimension losses. In particular there is no radius rescaling in these 44 tests.

The direct bound from the first row covers all radii at most $.3184$. Below squared radius $.15$ separation permits at most one point. Above it the logarithmic derivative on $[.3184,.45]$ is $m(1.5-1/R)$, negative with magnitude below $4m$. Partial summation with the count bound gives the stated short costs, including endpoint atoms. For longer distances [transfer.py](transfer.py) subdivides into 125 intervals with independently chosen constant Gaussian widths. The exponent in $R$ is convex. Checking both endpoints at the same width, including all 43 neighboring cap pairs, gives worst exponent below $-1.1166\cdot10^{-6}$. The infinite tail has exponent below $-.0955$. The numerical selector here has no logical role once the integer $j$ is chosen and $h_0=j/10000$ is checked by directed arithmetic. The source method with 130 intervals also passes. Partial summation gives the finite cap factor $4m(1+2m)$, and the final radius integral the factor $4m(2m+2)$ by splitting at rescaled radius 2. Thus $1+43\cdot4m(1+2m)+4m(2m+2)<600m^2$ suffices for the translated sum.

## Two-sided packet

I checked [the mixed integral and overlap](../../lead/spectral/packet.md) as in [the earlier audit](../lower/audit.md#detours). In particular the real width of the mixed integral on $x-V$ is $\sigma D/2$ and the center is $DV/\sqrt{1+D^2}$. The absolute Gram overlap contributes $\sigma^{-2m}$ and replaces $\gamma$ by $\delta=\gamma+(\sigma^2-1)/4$. These coefficients are both nonnegative on the new region, using $D_0>2.02$ above unit modulus and $1.48\cdot.99+1-D_0-.005>0$ below.

Only the long part uses an additional $C$. Here $0\le C<1.2$, including $C=0$ for the tail. The two residuals after rotating opposite corners average to $(h/\kappa)G$. Thus one can keep the squared cutoff $p(h/\kappa)^2$ at cost two when $|G|^2\ge p$. This uses the symmetry of the original restricted range in $|G|^2$. The remaining path matrix is $\operatorname{diag}(1,L)-(1,L)^\top(1,L)/(4\kappa)$, positive with determinant $Lh/\kappa$. Its contribution through the translated real Gaussian estimate is at most four times the inverse determinant power in units of $M^2$. The resulting comparison uses
$$
 4(\kappa-\kappa_0)=2(\sigma R_D-R_{D_0})-\sigma^2+1,\qquad
 \kappa/h\le\kappa_0/h_0\quad\Longleftrightarrow\quad C(g-g_0)\le g_0\delta .
$$
For $\sigma<1$, $2(.99)(.897)(1.48)>2(1.267)+.01$ suffices for the first sign. For $g>g_0$, necessarily $\sigma>1$ and $4C(g-g_0)\le1.2\cdot.233(\sigma-1)<(1+\ell_0)\delta$. The complementary cases follow by monotonicity. Hence the cutoff increases, every summand decreases and the multiplier decreases. This works at the actual center of the residual because the certified bound at the base parameters holds at every center. It does not impose $\kappa<2$ away from the base parameters.

The path estimates require only $M^2$ in the overlap. In units of $M^2\sigma^{-2m}L^{-m}\|u\|_4^4$, the short part costs less than three since $L<.236$ and the long part less than one by the checked polynomial prefactors. Together with the reciprocal cost this yields $8\cdot10^6 M^3$ after Cauchy–Schwarz. Indeed $L/R_D=\sigma-\Im z$, and symmetry gives $\|A_z^\ast\|_{4\to4}=\|A_z\|_{4\to4}$. Apply the induced norm to the spectral radius of $A_z^\ast A_z$ and use $8\cdot10^6<60^4$. This proves the claimed off-circle operator estimate.

The directed replays and their logs are listed in [the application note](README.md).

## Update on the shallower slope

I also checked [the further relaxation](../../a37/improve/slope.md) at e0c66fa. It is valid at both dimension thresholds in this review. For $r=1-\sigma\in(0,.01]$ the nonnegativity tests on $\gamma,\delta$ still pass with $1.23$ replacing $1.48$. Now $g\le g_0$, and
$$
 4(h-h_0)=\sigma(D+R_D)-(D_0+R_{D_0})+1-\sigma^2
 \ge r\big(.99\cdot1.897\cdot1.23-(D_0+R_{D_0}-2)-r\big)\ge0
$$
by $R_{D_0}<2.266$ and $.99\cdot1.897\cdot1.23>2.309$. At a fixed center and fixed $g$, the residual sum including its multiplier decreases with $h$. Replace $h$ by $h_0$, then evaluate the cap estimates at $\kappa'=h_0+g\le\kappa_0$. The first exponent in (4) increases with $\kappa$ since $\log \kappa-p h_0^2/\kappa$ does. The second exponent is nondecreasing since $I_-$ is nonincreasing, and the last exponent stays constant. The same prefactors suffice because $\kappa'<2$. This gives the two-sided packet at $D\ge D_0+1.23(1-\sigma)_+$ without changing the table of gains.
