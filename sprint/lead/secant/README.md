# An explicit packing exponent of 0.60440287

For the supremal occupied fraction of congruent ball packings in $\mathbb R^n$,
$$
 \boxed{\Delta_n<2^{-0.60440287\,n}\qquad(n\ge 2\cdot10^{16}).}
$$
This strengthens [the two-scale result](../final/), using [the secant packet](../../a37/ratio/secant/) and a later transition between the low and high parts of the reconstruction integral. The following strict lower bounds on $-\log_2(\Delta_n)/n$ use the same proof, with natural logs in the calculation. The [script](cert.py) verifies the new scalar and polygon estimates and gives [the numerical values](cert.log).

| Dimension at least | Exponent strictly greater than |
|---:|---:|
| $2\cdot10^{12}$ | 0.60440185666 |
| $4\cdot10^{12}$ | 0.60440232198 |
| $2\cdot10^{13}$ | 0.60440273806 |
| $2\cdot10^{14}$ | 0.60440284928 |
| $2\cdot10^{15}$ | 0.60440286271 |
| $2\cdot10^{16}$ | 0.60440287051 |
| $2\cdot10^{20}$ | 0.60440287071 |

## From the new packet to the slope

Use the notation of [the preceding contour proof](../final/). Keep the same rational tilt formula, replacing the data by the 21 vertices and 52 triples of the new script. We set
$$
 Y_0=2.135625,\quad A=\cosh(\pi Y_0),\quad
 c=.3124226,\quad t_*=.001220,\quad
 b=1.109361476040\frac{\pi c}{2A^2}.
$$
We now have $409<A<410$, $t<t_*$, $c<C_-(Y_0)$ and the midline ratio exceeds $2.031$ at the tip. The pole, modulus, curvature, length and interior derivative estimates still hold with this substitution. For the real-axis derivative one uses $1/409^2<.000006$.


Write $Q'=Q+X^2V^2$. The new geometric inequality is
$$
 .99999P(1+PV^2/2+(PV^2)^2/3)Q'>.962r.
$$
Indeed $0\le PV^2<1$ and $\pi(Y-Y_0)\ge-\frac14\log(1-PV^2)$. Keeping three terms in this logarithm and using $\pi|u|\le XV/(.99999Q')$ already proved there, we obtain $Y-Y_0\ge.2405|u|$. On the same grid of width $.0001$, the lower bound for the midline ratio derivative is now $1.0258$ and $\partial_u\log\sigma<.2004$. Since $1.0258\cdot.2405>1.23\cdot.2004$, we have
$$
 \Im z/\Re z\ge2.031+1.23(1-\sigma)_+
$$
as required by the packet. Its other constants, including the $300M$ bound and squared gap $.636615$, are unchanged. The coefficient bounding the cost of the new path is
$$
 \frac{410\gamma/c-.4\pi^2}{(.99999\pi)^2}<13.23 .
$$
The 46,982 directed checks verify $J>0$ and $J+13.23XV^2/(Q')^2<.99999$, giving the bank comparison just as in the preceding proof.

## A later transition for large $m$

For $10^{12}\le m=n/2<10^{16}$ apply the earlier argument with the same loss coefficient $3.65$. For $m\ge10^{16}$ use the [two-scale correction](../final/crossing.md), decreasing the coefficient of $\rho b z$ from $1.25$ to $1.01$ and replacing $2.41$ throughout by $2.17$. The sum of the three first derivative costs is bounded by $(1.01+1.16)\rho b$. The bounds $\eta<.005$ and $3.1\cdot10^{-6}<b<3.3\cdot10^{-6}$ hold. Consequently the minimum and left-edge proof there applies verbatim.


Take $x_*=X(1-.4\rho)$ in the notation of [the effective crossing proof](../../a55/crossing.md). Its [high-energy estimate](../exponent/low.md#other-boundaries) now gives
$$
 0<p-x_*\le\left(.55\cdot.4^2+\frac{1.01}{\pi/2-38\cdot.4\rho}\right)b<.744b .
$$
Thus the excess is at most $(2\sqrt2/3)1.58(.744b)^{3/2}<.97 b^{3/2}$. The linear penalty on the right is at least $1.01 b^{3/2}$ and on the detours at least $.46 b^{3/2}$. These retain the $.04 b^{3/2}$ margin needed in the [detour integral](../../a55/detour.md).

For the [descent bounds](../../a41/slit.md#tilt-estimates-and-assembly), the only change needed is the small-$v$ upper curvature comparison, now $.7(\pi/2)^2+87\rho/.4<2.5$. We still have $v\ge.4\rho>.000699$. For clarity, the local kernel error in the effective crossing proof is still below $.365$. Indeed, for $J=1.7+300v^2+2500\sqrt{v^2+10^{-6}}$ one has $J/v^{3/2}$ decreasing, and at $v=.000699$ we have $J<5$. Therefore
$$
 7\ell+6\ell^2+\frac J{.54\sqrt{mv^3}}
 \le \frac{7}{10^8\sqrt{.000699}}+\frac{6}{10^{16}(.000699)}
      +\frac{5}{.54\cdot10^8(.000699)^{3/2}}<.006.
$$
All the vertical and reconstruction tails use $mv$ at least as large as before, and the pole shift uses the same $v>.24$ whenever shifted. Thus the original reconstruction completes the proof.


Finally put $\tau=mb^2$ and let $\lambda$ be $3.65$ or $2.17$ as above. The normalized packet is applicable since $(2/\pi)(1-b)>.636615$. We have the explicit bound
$$
 -\frac{\log_2\Delta_n}{n}\ge
 \frac12\log_2(2\pi/e)+
 \frac b{2\log2}\left(1-\lambda\sqrt b-112b-\frac{3.35+\frac12\log\tau}{\tau}\right).
$$
It increases on each range and jumps upward at the transition. This proves all entries of the table. $\square$

