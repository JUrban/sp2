# An effective crossing theorem for low Gaussian packet thresholds

This version of the [localized slit argument](finite.md) works from $n=2\cdot10^{14}$. It accommodates both the explicit square-root bank and the optimal harmonic bank. It uses the [finite polynomial dual envelope](../../a43/polynomial.md) and [bank and descent estimates](../../a41/slit.md). Here and below $n=2m$ may be odd. Natural logarithms are used except for bit rates.

## Statement

Let $m\ge10^{14}$, $2\le Y_0\le 2.25$, $A=\cosh(\pi Y_0)$ and $.30\le c\le C_-(Y_0)$ from the bank estimate, or $.30\le c\le c_*$ from [the harmonic variant](../../a41/optimal.md). Put
$$
 b=\frac{\pi c}{2A^2},\quad \rho=\sqrt b,\quad \tau=mb^2,\quad
 \eta=5.2\rho+650b+\frac{5+\tfrac12\log\tau}{\tau},
 \qquad q_0=\frac2\pi(1-(1-\eta)b).
$$

Suppose every finite normalized family in $\mathbb R^n$ of gap $q\ge q_0$ satisfies
$$
 |Z(1/2+iY)-i|^m |f(Z(1/2+iY))|\le m^2\qquad (Y\ge Y_0).
 \tag{1}
$$
Here normalization, gap $q$ and the off-diagonal form $f$ are as in [the finite-set proof](../../a15/slit.md#normalization-and-packets). Then for **every** finite family with separation $r>0$, real weights $u_i$ and $t>0$ one has
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}\le
 \left(\frac{m q_0}{\pi r^2 t}\right)^m\sum_i u_i^2,
 \quad
 -\frac{\log_2\Delta_n}{n}\ge
 \frac12\log_2(2\pi/e)+\frac{(1-\eta)b}{2\log 2}.
$$

## Contradiction setup

Use the normalized crossing pair of the finite-set proof, assume $q\ge q_0$ and use (1). We have
$$
 1.36\cdot10^{-6}<b<7\cdot10^{-6},\qquad \rho<.00265,\qquad
 \tau>184.9,\qquad 0<\eta<.05,\qquad q_0>.6366 .
$$
For the upper bound on $\eta$ split at $b=1.7\cdot10^{-6}$ and use $\tau\ge289$ above the split.

Keep $p=2/\pi$, $T=1/p$ and the analytic functions $Z,D,P$ from [the envelope proof](../../a15/README.md). Take $U$ according to the chosen bank, $d=2b$, $\lambda=2.2\rho$, $z=w+d$ and
$$
 h=U-\lambda b z-5.1 b^2\frac{z}{1.7\rho+z},\quad
 F=D+h,\quad F_x=F-xZ,\quad X=F'/Z',\quad W(w)=e^{w^2}\frac{b^2}{(w+3b)^2}.
$$
By crossing and reflection,
$$
 H(w)=W(w)e^{m(D(1-w)+h(w))}f(Z(1-w))
 =W(w)\left(e^{mF(w)}G(Z(w))-e^{m(D(1-w)+h(w))}\right).
$$
Here $G(Z)=\int e^{-m x Z}\,d\nu(x)$ for a positive measure. We work in $-d\le\Re w\le1$ with cuts on $\Re w=1/2$, $|\Im w|\ge Y_0$. The window pole lies outside. The contour justifications of [the slit proof](../../a14/slit.md#contour-integrals-and-reconstruction) apply. The crossing identity, conjugation, and $\Re U$ bounded on the cut strip including both banks suffice for the large heights and notch limits. The window has modulus at most $e^{1-(\Im w)^2}$ on the strip. Its integral in absolute value against $|dw|/(2\pi)$ on each vertical segment is less than one.

By [the descent theorem](../../a41/slit.md), $X$ increases strictly. At $s=0$, $F'(0)>0$, and $F'(-1.5b)<0$ since $D'(0)=0$, $D''(0)=1$, $|D'''|\le88$ and $|h'|\le1.01 b$ on the real segment. Also $F'(-.985b)>0$ from $|U''|\le6b$ and the derivative losses at most $5.2\rho b$. Thus $s_0=X^{-1}(0)\in(-1.5b,-.985b)$ minimizes $F$ on the segment. We have
$$
 F(s_0)\ge(-.5-5.2\rho-150b)b^2 .
 \tag{2}
$$
In fact, with $\kappa=5.2\rho$, on $[-2b,0]$ Taylor's formula and the lower bound $-3\rho b z$ on the rational term give
$$
 F(s)\ge s^2/2+b s-\kappa b(s+2b)-132 b^3
 \ge(-.5-\kappa-\kappa^2/2-132 b)b^2.
$$

## The displaced boundary

On $\Re w=-d$ we claim $|H/W|\le e^{mC}$ for
$$
 C=(-.5-\eta+500b)b^2.
$$
Write $a_t(y)=\Re Z(1+t+iy)$ and $J_t(y)=\Re D(1+t+iy)-\log a_t(y)$. The real gap estimate gives an upper bound on the log modulus divided by $m$ of
$$
 J_d(y)+\Re U(-d+iy)-5.1b^2 y^2/(1.7^2 b+y^2)-I_+(q_0 a_d(y)),
$$
where $I_+(u)=u-1-\log u$ for $u>1$ and zero otherwise. Here $\Re U\le0$.

The [displaced-edge calculation](../../a14/slit.md#the-displaced-edge) gives $J_d\le(2+20000b)b^2$. The same bounds hold up to $d\le.000014$ since $.98/y$ and $.48$ remain valid lower bounds for $a_t$ on the two ranges. For $|y|\ge.01$ the rational penalty exceeds $4 b^2$, which suffices. For $|y|\le.01$ we have $a_t>1.5$, $|Z'|\le2$, $|Z''|\le5.60$ on $0\le t\le d$ by the bounds $|Z''|\le38$, $|Z'''|\le300$ and the values $Z(1)=Z'(1)=T$, $Z''(1)=2T^3/3$. Thus
$$
 |\partial_t^3 J_t|\le88+300/1.5+3\cdot2\cdot5.60/1.5^2+2(2/1.5)^3<310 .
$$
Since $J_0=\partial_t J_0=0$ and $\partial_t^2 J_0\le1$ this gives $J_d\le(2+414b)b^2$. On $1.7\rho\le |y|\le.01$ the penalty is at least $2.55 b^2$. Here one needs $.05-414b\ge\eta-500b$, which holds.

In the rest, $|y|\le1.7\rho$, both bank choices have $|U'''|\le24b$ up to height $.01$ by the Cauchy disk of radius $.5$ and $|U'|\le3b$ up to height $.51$. Since $U$ is odd near zero, on the segment from $iy$ to $-d+iy$,
$$
 |U'-b|\le12b(d^2+y^2)\le35b^2,\qquad
 \Re U(-d+iy)\le-2b^2+70b^3.
$$

By Cauchy's estimate with radius $.09$ applied to $Z'''$, $|Z^{(4)}|\le 300/.09$ in this rectangle. Consequently
$$
 \Re Z''(1+d+iy)\le 2T^3/3+300d+(300/.18)y^2<2.63 .
$$
With $Z(1+d)\ge T(1+d)$, vertical integration yields
$$
 q_0 a_d(y)\ge 1+\xi-.84y^2,\qquad
 \xi=(1+\eta-2b)b .
$$
By convexity and the tangent at $1+\xi$,
$$
 I_+(q_0 a_d(y))\ge \xi^2/(2(1+\xi))-.84(1+\eta)by^2
 \ge(.5+\eta-3b)b^2-\frac{5.1}{2\cdot1.7^2}by^2.
$$
This proves the claim since the rational penalty absorbs the last term and $414+70+3<500$.

## Other boundaries

The bank estimate gives $|H/W|\le m^2e^{-1.1mb^{3/2}}$. On the right boundary of the strip put $x_*=X(1-.6\rho)$. Then
$$
 0<p-x_*\le\left(.55\cdot .6^2+\frac{1.01}{T-38\cdot .6\rho}\right)b<.87b
$$
by $h'\le0$ near 1 and the estimate on $p-P$ in the [slit proof](../../a14/slit.md#low-real-saddles-and-the-high-tail). For $x_*\le x\le p$ the [envelope excess](../../a12/poisson.md#high-energy-cutoff) is at most $4\sqrt3(.87b)^{3/2}/3<2b^{3/2}$. Indeed $p-P(1-v)\ge v^2/3$ near the endpoint and $1/x<2$ on the range.

It follows as in the [finite slit proof](../../a15/slit.md) that the right-hand part of $H/W$ from $x>x_*$ and the subtracted term cost at most $(m^2+3)e^{-.2 m b^{3/2}}$. This uses the polynomial envelope above and $\Re h\le-2.2 b^{3/2}$ on the right, with $\Re D(1+iy)=\log a_0(y)$ and $\Re D(-iy)\le0$. For $x\ge1$ the bound $a^m\int_{[1,\infty)}e^{-m a x}d\nu(x)\le 2$ for all $a>0$ follows from the real crossing relation for $a\le1$ and pointwise maximization on $a\ge1$.

After multiplication by $W$ and integration with $|dw|/(2\pi)$ these five pieces together cost less than $.01 b e^{mC}$, since $m b^{3/2}>150000$ and $6m^2 e^{-m(.2 b^{3/2}-b^2)}<.01b$. The left integral costs at most $.51 b e^{mC}$ by integrating $e^{4b^2}b^2/(b^2+y^2)$.

## The low-energy integral

For $0\le x\le x_*$ put $s=X^{-1}(x)$, $v=1-s$, $\ell=(mv)^{-1/2}$ and $a=F_x''(s)/(2v)$. The descent theorem gives $v\ge.6\rho$, $.1\le a\le1.25$. We claim
$$
 \int_{\Re w=1} W(w)e^{mF_x(w)}\frac{dw}{2\pi i}
 \ge .09\ell W(s)e^{m F_x(s)} .
 \tag{3}
$$

Move the central part of this vertical at heights $\pm1.9$ to the saddle line through $s$. All tails and connectors have a phase gap $.2$ by the descent theorem. For $|y|\le.001$,
$$
 |F_x'''(s+iy)|\le 6+4000v=:J .
$$
For $v\ge.1$ use $400$. Otherwise $p-x\le v^2+2.02 b$ by the integral for $p-P$, since $\sin(Tv)\ge .99Tv$ for $v\le.1$. Also
$(D-xZ)'''(1)=-2T^2/3+(p-x)Z'''(1)$ and $|(D-xZ)^{(4)}|\le(88+300p)/.09$ by Cauchy's estimate throughout the connecting segment, while $|h'''|\le24b+7\rho$. These imply the displayed bound.

Set $y=\ell u$ and divide the integral by $\ell W(s)e^{mF_x(s)}/(2\pi)$. As in [the localized argument](finite.md#kernel-and-error-estimates), compare with the integral of
$$
 e^{-a u^2}\left(1+\frac{i\ell u}{s+3b}\right)^{-2}
$$
over the real line. The modulus of the rational factor is at most one. For $|y|\le.001$, both phases without the window give moduli at most $e^{-.1u^2}$ after division by the central exponential. Thus the cubic Taylor remainder and the change in $e^{w^2}$ cost at most
$$
 21\ell+30\ell^2+\frac{100J}{6\sqrt{mv^3}}<.81 .
$$
Here we integrated $(2.1\ell |u|+\ell^2 u^2+Jm\ell^3|u|^3/6)e^{-.1u^2}$. The bound decreases with $m,v$ and $v>.000699$.

At larger heights on the central vertical the cost is at most $3.8\ell^{-1}e^{-5\cdot10^{-10}mv}$. This cost, the omitted Gaussian tail and the tails and connectors beyond height $1.9$ sum to less than $.001$ using $mv>6.99\cdot10^{10}$, $W(s)\ge b^2/4$ and the phase gap $.2$. Since $\ell^2/(s+3b)^2<.0049$ by $2/(2.25\tau)$ for $s\le.5$ and $4/(m v)$ otherwise, the real part of the comparison integral is at least $.92\sqrt{\pi/1.25}$, by $\Re(1+iz)^{-2}\ge1-3z^2$ for real $z$ and the second moment. This proves (3) by conjugation and $(.92\sqrt{\pi/1.25}-.811)/(2\pi)>.09$.

Integrating $H$ around the slit strip and using the other boundary estimates and (3) now gives
$$
 \int_{[0,x_*]} \ell W(s)e^{m F_x(s)}\,d\nu(x)\le 6 b e^{mC}.
 \tag{4}
$$
The low energies lie in a bounded interval of finite measure, so the change of order presents no convergence issue.

## Reconstruction

For $-2b\le s\le1$ one has
$$
 e^{-m F(s)}/W(s)\le4.1 e^{-m F(s_0)}.
 \tag{5}
$$
Indeed $F''\ge1-(176+10)b>.99$ on the negative interval. For $r=(s-s_0)/b$ this gives a ratio at most
$(2.015+r)^2e^{-.495\tau r^2}<4.1$ by $\log(1+t)\le t$ for $t>-1$. On the positive interval use $F(s)\ge F(0)$ and $4b^{-2} e^{-.495\cdot.985^2\tau}<1$.

Apply Cauchy's formula at real $u\in[-b,3/4]$ with the factor $1/(w-u)$. The previously bounded boundary pieces now cost at most $e^{mC}$ since the new factor costs at most $1/b$. For each low energy move the central part of its right-hand integral to $s$ if $|s-u|\ge\delta=.5/\sqrt m$, and otherwise to $s'=s-\delta$ if $s<u$ and $s'=s+\delta$ if $s\ge u$. In the first case write $s'=s$. These lines are inside the strip since $\delta<.037b$. A residue is picked up exactly when $s<u$.

The shifted integral including connectors and tails has modulus at most
$$
 3.2\sqrt m\,\ell W(s)e^{m F_x(s)} .
 \tag{6}
$$
In fact the pole factor costs at most $1/\delta$, and on the shifted line $|W|\le 1.1 W(s)e^{-y^2}$ by $s+3b>1.5 b$. If displaced, $v>.24$. For $|y|\le1$ the horizontal loss in the phase from the displacement is at most
$$
 200\delta y^2+31\delta^2,
$$
since $F_x'(s)=0$, $|\Re F_x'(s+iy)|\le200 y^2$ by real symmetry and $|F_x'''|\le400$ up to height one, and $|F_x''|\le62$ on the horizontal. These follow from the strip derivative bounds with $|U'''|\le500b$ and $|U''|\le120b$ there by the same Cauchy disks. For $|y|\le.001$ the coefficient of $\delta^2$ sharpens to $1.5$ by $F_x''(s)\le2.5v$ and $400(.001+\delta)<.401$.

Consequently the small heights after displacement have drop at least $.09vy^2-1.5\delta^2$, costing a coefficient at most
$$
 \frac{1.1 e^{.375}}{2\pi\cdot .5}\sqrt{\pi/.09}<3.02
$$
in (6). From $.001$ to 1 after displacement the drop is at least $.0004 v y^2$ since $200\delta+31\delta^2/.001^2<.0001\cdot.24$. From 1 to 1.9 the loss is at most $16\delta$ by the central derivative bound. Without displacement use the unmodified drop. These contributions and the connectors and outer tails together cost less than $.01$ in (6) by the tail estimates used for (3).

After division by $W(u)e^{mF(u)}$ the residues contribute
$$
 \int_{s<u} e^{-mxZ(u)}\,d\nu(x)\le 4.1\cdot6\cdot1.01\sqrt\tau\,e^{m(C-F(s_0))}
$$
since $-x Z(u)\le F_x(s)-F(s)$, by (4), (5) and $\ell^{-1}\le1.01\sqrt m$. Equations (4)–(6) and Cauchy's formula therefore give
$$
 R(1/Z(u))=\frac{H(u)}{W(u)e^{mF(u)}}
 \le 105\sqrt\tau\,e^{m(C-F(s_0))}
 \le 105 e^{-5}<.71 .
$$
Here $4.1(6(3.2+1.01)+1/\sqrt{184.9})<105$, and the exponent uses (2) and the definition of $\eta$.

Finally $q_0 Z(1+b)>1$ since $Z(1+b)\ge T(1+b)$ and $\eta>2b$. Thus the real gap bound is strictly below one on $t\ge1/Z(-b)$. For $t\le1/Z(3/4)<.81$ monotonicity of $G$ gives $R(t)\le .81^m+.71<1$. This contradicts the normalized maximum of one. Undo the normalization and pass to arbitrary packings as in the [finite slit proof](../../a15/slit.md#consequences), proving both claims.

