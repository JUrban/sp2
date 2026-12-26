# The Laguerre packet with the full slit slope

With the [Laguerre packet theorem](../a42/laguerre.md) and [the full bank profile](../a41/optimal.md), the unrestricted density bound of [the finite transfer](laguerre.md) improves to
$$
 -\frac{\log_2\Delta_n}n\ \ge\ \frac12\log_2(2\pi/e)+1.2112\cdot10^{-6}
 \qquad(n=2m\ge 2\cdot10^{24}).
$$
Here are the changes in that transfer. Use
$$
 Y_0=2.2238,\qquad A=\cosh(\pi Y_0),\qquad c=.31406243,\qquad
 b=\frac{\pi c}{2A^2},\qquad \rho=\sqrt b,\qquad \eta=.0044 .
$$
Then $q_0=(2/\pi)(1-(1-\eta)b)>.6366$, $b=1.686532992\ldots\cdot10^{-6}$ and $\rho=.001298665\ldots$. The finite Gaussian operator conclusion holds with this $q_0$. See [the directed checks](sharp.py) and [output](sharp.log).

Take $U$ as constructed in [Astra 41](../a41/optimal.md), via the [optimal slit integral](optimal.md), so $U'(0)=b$ and $U$ is odd near 0. Take $z=w+2b$ and
$$
 h=U-.92\rho b z-2.7 b^2\frac{z}{1.75\rho+z}.
$$
The [quadrature check](../a41/optimal.py) verifies the packet threshold $D>2.1215$ and that the bank profile is available at this $c$. The [slit descent estimates](../a41/slit.md#other-rational-terms) apply with these parameters, including the version for this $U$. In particular the bank exponent after accounting for the new linear term is at most $-.46mb^{3/2}$ with prefactor $11$ by subtracting the diagonal. The right edge of $U$ has zero real part. We may retain central height $2.1$ from the finite transfer as well. On heights $|y|\ge 2.1$ its estimate of $\Re F_x$ uses just $|\Re U|\le1/(\pi A)<.00059$, and the central $|F_x'|\le16$ follows with the stated $.05$ disk bound of Astra 41. On the real interval $|h'|\le1.01b$, $h'<0$ on $[.5,1]$, and $|U''|\le6b$. Up to height $.01$ we have $|U'''|\le24b$.

## Saving on the left boundary

We claim that one can take $C=-.5035 b^2$ in $|H/W|\le e^{mC}$ on the left. The displaced-edge estimates from [the finite transfer](laguerre.md#left-edge) hold since $b$ is still in the indicated range. Write $v=y^2/b$. The rational term in $h$ supplies the penalty $b^2 R(v)$ where
$$
 R(v)=\frac{2.7v}{1.75^2+v}.
$$
For $|y|\ge7.5\rho$, $J_d\le(2+20000b)b^2$ and $\Re U\le0$, so $R(v)\ge R(7.5^2)>2.56$ suffices. For $|y|\le7.5\rho<.01$ use
$$
 \Re U(-2b+iy)\le-2 b^2+24 b^2(4b^2+y^2)
$$
by oddness and the local third derivative estimate as in [the lowered slit proof](low.md#left-edge-and-minimum). Thus $J_d+\Re U\le.04b^2$, which suffices for $v\ge1.2$ by $R(1.2)>.59$.

For $0\le v\le1.2$, the improved $J_d\le(2+406 b)b^2$ gives $J_d+\Re U\le.00074 b^2$. The vertical Taylor inequality now uses
$$
 |\Re Z''(1+2b+iy)|\le 2T^3/3+600 b+2813\cdot.6 b<2.6 .
$$
Indeed $|Z'''|\le300$ for the horizontal displacement, and $|Z^{(4)}|\le2813$ on the vertical by Cauchy's estimate with radius $.4$ and $|Z|\le3$. The first vertical derivative of the real part vanishes at zero. Therefore
$$
 q_0 a_d(y)\ge1+\xi-.83 b v,\qquad
 \xi=(1+\eta-60b)b > .83 b\cdot1.2.
$$
Since $I_+'(1+x)\le x$ for $x\ge0$, integrate to obtain
$$
 I_+(q_0 a_d(y))\ge
 \frac{\xi^2}{2(1+\xi)}-b^2\left(.83(1+\eta)v-.83^2 v^2/2\right).
$$
The first term exceeds $.50429 b^2$. The bracket is at most $R(v)$ since $2.7/1.75^2>.83(1+\eta)$ and $2.7/1.75^4<.83^2/2$, using $(1+x)^{-1}\ge1-x$. This proves the claimed left bound.

With $\kappa=(.92+2.7/1.75)\rho$ and $-1.5b<s_0<0$ as before, the Taylor cost in estimating the real minimum can be taken to be $58b^3$ since $15(1.5)^3+3(1.5)^2<58$. Hence
$$
 F(s_0)\ge(-.5-\kappa-\kappa^2/2-58b)b^2>-.50332 b^2 .
$$

## Shorter cutoff and reconstruction

Set $x_*=X(1-.1\rho)$. Then
$$
 0<p-x_*\le\left(.55\cdot.1^2+\frac{1.01}{T-38\cdot.1\rho}\right)b<.66b,\qquad x_*>.633 .
$$
The unperturbed inverse $\sigma_x=P^{-1}(x)$ satisfies $1-\sigma_x\le\sqrt{2(p-x)}$ on $[x_*,p]$ since $p-P(1-v)\ge.5v^2$ for $0\le v\le.01$. Thus the [excess integral](../a12/poisson.md#high-energy-cutoff) is at most
$$
 \int_{x_*}^p\frac{\sqrt{2(p-x)}}{x_*}\,dx
 \le\frac{2\sqrt2}{3\cdot.633}(.66 b)^{3/2}<.81b^{3/2}.
$$
Therefore the linear penalty on the right leaves an exponent at most $-.11m b^{3/2}$ with the same polynomial prefactor in the bound for the high energies. The diagonal is cheaper still.

In the finite saddle argument we need only $.1\le F_x''(s)/(2(1-s))\le220$ on $s\le1-.1\rho$. The lower bound is the local descent estimate. The upper bound follows directly from the [original finite saddle estimate](../a15/slit.md#a-finite-saddle-estimate), using $|h''|\le11b$ and $b/(1-s)\le10\rho$ in it. Indeed for $s\ge0$ use
$$
 F_x''(s)\le388(1-s)+38(.823(1-s)^2+2.02 b)+11b ,
$$
and for $s\le0$ the elementary bounds suffice. For the local third derivative at $|\Im w|\le .001$ on a saddle vertical, use $|F_x'''|\le88+300p+24b+6\cdot2.7\rho/1.75^3<400$ directly, also when $.1\rho\le1-s<.6\rho$. Also $m(1-s)^3>1.9\cdot10^{12}$, so the Gaussian comparison error is still below $.014$. The reconstruction with the original $W=e^{w^2}$ works as in the finite transfer since $.00018 m b^2>5\log m$ and $\eta>14b$. Finally $(1-\eta)b/(2\log 2)>1.2112\cdot10^{-6}$ gives the stated gain.
