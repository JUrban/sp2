# Lowering the slit to 2.49545

Use [the sheared packet estimate](../a33/radial.md) in place of the packet in [the finite proof](../a15/slit.md). Here are all changes needed to that proof for a much lower slit. We use its polynomial envelope, [the descent estimates](../a12/descent.md) and [the sharp slit calculation](optimal.md). For $n=2m\ge2\cdot10^{24}$ define
$$
 Y_0=2.49545,\quad A=\cosh(\pi Y_0),\quad c=.31575,\quad
 b=\frac{\pi c}{2A^2},\quad \rho=\sqrt b,\quad \eta=.0034,
 \quad q_0=\frac2\pi(1-(1-\eta)b).
$$
For any finite family of points $X_i$ at separation $r>0$ in $\mathbb R^n$, all real weights and every $t>0$,
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}\le
 \left(\frac{m q_0}{\pi r^2 t}\right)^m\sum_i u_i^2 .
$$
Consequently the unrestricted packing density satisfies
$$
 -\frac{\log_2\Delta_n}n\ \ge\ \frac12\log_2(2\pi/e)+2.2116\cdot10^{-7}.
$$
The [directed checks](low.py) give $3.07\cdot10^{-7}<b<3.08\cdot10^{-7}$, $.000554<\rho<.000555$, $q_0>.6366195$ and the quoted gain, with [output](low.log).

## Contour and banks

Normalize jointly and assume $q\ge q_0$ as in the finite proof. Use $p=2/\pi$, $T=1/p$, and all the notation there. Replace its tilt by
$$
 U=\frac cA\frac{\sin(\pi w)/A}{1+\sqrt{1-(\sin(\pi w)/A)^2}},
 \quad z=w+2b,\quad
 h=U-2.2\rho b z-5.1b^2\frac z{1.65\rho+z}.
$$
The slit geometry is unchanged. The packet norm holds for $Y\ge Y_0$ by the midline checks of [Astra 33](../a33/radial.md). Thus $|Z(.5+iY)-i|^m |f(Z(.5+iY))|\le4$ by subtracting the diagonal. For $t=e^{-\pi Y}$ the exact integral in [the sharp slit calculation](optimal.md#comparing-the-elementary-coefficient) gives
$$
 L(Y)\cosh(\pi Y)\ge
 \frac1\pi-t\left(\frac14+\frac{Y^2}{1-2Yt}+(Y+1/\pi)t\right)> c+3\cdot10^{-6}.
$$
Indeed, use the displayed lower bound on $L(Y)$ in that calculation and $\cosh(\pi Y)\ge1/(2t)$. The right side increases for $Y\ge Y_0$ and the check at $Y_0$ suffices. Hence $\Re U=c/\cosh(\pi Y)$ on the banks costs at most the available margin and
$$
 |H/W|\le4 e^{-1.1m b^{3/2}}
$$
there. As before $\Re U=0$ on $\Re w=0,1$, $\Re U\le0$ on $\Re w=-2b$, and $|U|\le c/A<.00025$ on the cut strip. We keep $W=e^{w^2}$.

## Left edge and minimum

The derivative formula of [the slit proof](slit.md#the-analytic-tilt) gives $|U'|\le1.00001b$ on the real segment, and $|U'|\le 2.61b,22b$ on $|\Im w|\le .51,1.2$ respectively by $|\sin(\pi w)|,|\cos(\pi w)|\le\cosh(\pi\Im w)$ and $A>1269$. Cauchy's estimates therefore give $|U''|\le6b$ and $|U'''|\le24b$ up to height $.01$, and $|U'''|\le1101b$ up to height one. The rational term in $h$ has first three derivatives bounded on the strip by $5.1\rho b/1.65$, $4b$ and $.004$ respectively. In particular $|h'|\le1.01b$ on the real segment and $|h''|\le10b$ there. Also $h'<0$ on $[.5,1]$.

Write $J_d,a_d$ as in [the displaced-edge proof](slit.md#the-displaced-edge), with $d=2b$. Its bounds hold unchanged for $d<10^{-6}$, in particular $\Re Z>0$ throughout the strip and $J_d\le(2+20000 b)b^2$. For $|y|\ge1.65\rho$ the rational penalty at $w=-d+iy$ is at least $2.55b^2$, hence $|H/W|\le e^{-.51m b^2}$. For smaller heights, at all $1+t+iy$ with $0\le t\le d$ we are within $.001$ of 1, so $|Z''|\le2T^3/3+300\cdot.001<2.89$, $|Z'|\le2$ and $a_t>1.5$. Thus
$$
 |\partial_t^3 J_t|\le88+300/1.5+3\cdot2\cdot3/1.5^2+2(2/1.5)^3<304,\quad
 J_d\le(2+406 b)b^2 .
$$
Since $U$ is odd near 0,
$$
 |U'(s+iy)-b|\le12b(4b^2+y^2)\quad(-2b\le s\le0).
$$
Integrating from the imaginary axis shows $J_d+\Re U\le.00015b^2$. The horizontal Taylor bound at 1 and vertical Taylor bound just given yield
$$
 q_0 a_d(y)\ge 1+\xi-.921y^2,\qquad
 \xi=(1+\eta-60b)b.
$$
Indeed $Z(1)=Z'(1)=T$ and the absolute horizontal quadratic error before multiplying by $q_0$ is at most $19d^2$. The tangent inequality at $1+\xi$ now gives
$$
 I_+(q_0 a_d(y))\ge \frac{\xi^2}{2(1+\xi)}-.921(1+\eta)b y^2
 \ge .50338 b^2-\frac{5.1}{2\cdot1.65^2}b y^2 .
$$
The rational term supplies this last penalty. Thus $|H/W|\le e^{mC}$ with $C=-.5032b^2$ everywhere on the left.

On $[-2b,0]$, with $\kappa=(2.2+5.1/1.65)\rho$, we have
$$
 F(s)\ge s^2/2+b s-\kappa b(s+2b)-200 b^3
 \ge(-.5-\kappa-\kappa^2/2-200b)b^2>-.50301 b^2
$$
by $|D'''|\le88$, the real derivative bounds on $U$ and completion of the square. In particular the minimum exceeds $C$ by at least $.00019b^2$ once it is located on this segment.

## Descent on the shorter rectangle

Keep $x=X(s)$, $v=1-s$ from the finite proof. On $0\le y\le1$ the derivative of the unperturbed drop $H_0(y)$ is at least $vy/500$. The [short-height perturbation argument](../a12/slit.md#short-heights) costs at most $(1101+154)bvy<.0004vy$. Here the real part of $U$ vanishes on the right, the rational penalty is favorable, and $h'\le0$ for $s\ge.5$. On $|y|\le.001$ the local unperturbed estimates in the finite proof still give a drop at least $.1v y^2$ after this cost.

At larger heights a stronger unperturbed estimate is useful. For $0\le s\le1$ and $|y|\le.5$ we have $\Re Z'(s+iy)\ge.08$. Indeed the boundary inequalities in [the elementary bounds](../a12/descent.md#elementary-bounds) give $\Re Z'>.159$ on both vertical edges up to height 1 by $p/4>.159$ and $T/\cosh^2(T)>.159$. Compare on the rectangle of height $|y|\le1$ with
$$
 .159\cos(\pi y/2)\cosh(\pi(s-.5)/2)/\cosh(\pi/4).
$$
The unperturbed derivative argument thus gives $H_0'(y)\ge.4\cdot.08vy$ on $[0,.5]$. By monotonicity $H_0(y)\ge.004v$ for $y\ge1$. When $v\le.07$ we use instead $H_0(y)\ge1/18-9v^2>.01$ from [the curvature-independent estimate](../a12/descent.md#tail-bound-independent-of-the-curvature), whose calculation up to the inequality $1/18-9v^2$ holds on this larger range. For $s<0$ the lower bound is $\frac12\log2-26|s|>.34$. The perturbation costs at most $.00025+13b$, since $U(s)\ge0$ for nonnegative $s$ and $|U(s)|\le3b^2$ otherwise. We conclude that
$$
 F_x(s)-\Re F_x(s+iy)\ge.0003v\min(y^2,1)\qquad(|y|\le2.35).
$$
In particular $X$ increases strictly, and its zero lies in $(-1.5b,0)$ by the same real derivative estimates as before. This proves the claimed minimum bound.

For $0\le x\le p$ we now have $F_x(s)>-.55$ on the real segment: $D(s)-pZ(s)$ is decreasing there by $(P-p)Z'\le0$, and its value at 1 is $\log T-1$. For $|y|\ge2.35$ we have $\Re F_x<-.84$ on the cut strip. In fact $\Re(1/(1-w))\ge0$, so integrating $D'=1/(1-w)-\pi w/\sin(\pi w)$ from the right gives
$$
 \Re D(w)\le-\log(2.35)+1.001\frac{2.56\pi}{\sinh(2.35\pi)}
$$
by monotonicity of $\sqrt{1+y^2}/\sinh(\pi y)$ there. Thus all central contour shifts in the finite proof can use height $2.35$ in place of $3.5$, leaving more than the required $.13$ exponent margin.

## Tail, saddle and conclusion

Take $x_*=X(1-.6\rho)$. Then
$$
 0<p-x_*\le \left(.55\cdot.6^2+\frac{1.01}{T-38\cdot.6\rho}\right)b<.85 b .
$$
The [excess integral](../a12/poisson.md#high-energy-cutoff) is at most $4\sqrt3(.85 b)^{3/2}/3<2b^{3/2}$. The linear penalty on the right thus gives (5) in the finite proof with exponent $-.2mb^{3/2}$ in place of $-mb^{3/2}$, by the same polynomial envelope. The diagonal costs at most $e^{-2.2m b^{3/2}}$.

For $x\le x_*$ the local saddle estimate (6) in the finite proof is unchanged. Indeed $v\ge.6\rho$, $mv^3>3.6\cdot10^{13}$, and $.1\le F_x''(s)/(2v)\le220$ by the same estimate using $|h''|\le10b$ and $b/v\le\rho/.6$. The local bound $|F_x'''|\le400$ follows from the stated derivatives. The integrated Gaussian comparison error is below $.014$, and the remaining vertical tail uses $.0003\cdot10^{-6}mv$ in the negative exponent, still negligible. The outer tails and connectors use the stronger $.29$ gap (or just $.13$). On the central rectangle $|F_x'|\le16$ persists, since the Cauchy bound for $U'$ with radius $.1$ is at most $.0025$ and $2.35+.1<Y_0$.

Now the reconstruction from (7) of the finite proof through its conclusion applies. The bank, high-energy and subtracted integrals together cost less than $m^{-10}e^{mC}$ since $m b^{3/2}>10^{14}$ and the rates above suffice. In place of $5m b^{5/2}$ use $.00019m b^2>5\log m$, valid at $10^{24}$ and increasing relative to $\log m$ thereafter. At the final real gap check use $\eta>14b$. Therefore $q\ge q_0$ is impossible in the joint normalization. Scaling back and applying the finite packing conversion proves the claims since $(1-\eta)b/(2\log 2)>2.2116\cdot10^{-7}$.
