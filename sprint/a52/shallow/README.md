# Audit of the shallow contour at 2d2a17f

I found no gap in [the shallow proof](../../lead/shallow/README.md), its [certificate](../../lead/shallow/cert.py), or [the packet slope 1.23](../../a37/improve/slope.md). I checked the changes against [the paired-pole proof](../../lead/paired/README.md) and [the earlier geometry](../../lead/spectral/README.md). My independent lower endpoints for $-\log_2\Delta_n/n$ are

| Dimension | Lower endpoint |
|---:|---:|
| $2\cdot10^{14}$ | .604402815178738363 |
| $2\cdot10^{16}$ | .604402830372058521 |

These give the strict density bounds in the paper. All seven stated gain floors pass. The original shallow and paired scripts reproduced both logs. The independent replays below use **exact integer polynomial signs on each entire segment** and **one height evaluation** for the modulus cost. They rely on the analytic proof, with [the earlier packet audit](../new/audit.md) and [the crossing audit](../lower/audit.md) for the inputs.

## Exact polygon certificate

[polygon.py](polygon.py) reads only the two literal integer arrays of the source. It checks all 53 pole triples, the slope factor, the ordering and total variation of the 21 vertices, $B+T<1$, $T<X(B)$ by cross multiplication on the unique relevant segment, $T^2+B^2<.345$ and $|1+(T+iB)^2|<1$. The vertices imply $0\le X<V$ for $V>0$. The variation gives the length bound $.55+2(.25195)$.

On each of the 20 segments let $s\in[0,\infty]$ and set $D=10^{12}$, $H=D(1+s)$,
$$
 v=D(V_0+sV_1),\qquad x=D(X_0+sX_1),\qquad V=v/H,\quad X=x/H .
$$
Thus the usual affine parameter is $s/(1+s)$. Set
$$
 q=H^2+x^2-v^2=H^2Q,\quad p=2(v^2-x^2)H^2-(v^2+x^2)^2=H^4PV^2 .
$$
A degree $k$ polynomial with all coefficients nonnegative and positive constant and leading coefficients, divided by $(1+s)^k$, is positive over the closed parameter range. Five tests on each segment use this fact for
$$
 100q-69H^2,\quad 9H^2-25(x^2+v^2),\quad p,\quad
 4\cdot314159\cdot99999q-10^{12}xv,\quad
 99999p(2H^4+p)q-204800xvH^8 .
$$
The fourth uses $\pi>3.14159$. The last is the required height inequality multiplied by $200000H^{10}V^2$. On the first segment divide the third and fifth polynomials by $s^2$ exactly to obtain the strict tests at the limiting ratio as well.

For one pole put $h=TH$, $y=v\pm BH$ and $m=x^2+y^2-h^2$. The summand of $J$ is
$$
 \frac{dH^2m}{m^2+4h^2y^2}.
$$
Each denominator is strictly positive, since a zero requires $V=B$ and $X=T$, excluded by the exact pole-location tests. Summing these fractions over all 106 signs without reduction gives $J=N/L$. Two further coefficient tests prove strict positivity of
$$
 N,\qquad (99999q^2-1335000xv^2H)L-100000q^2N
$$
in degrees 424 and 428 respectively. They are exactly the two required signs for $J$. All 140 tests pass directly with no subdivision. See [polygon.log](polygon.log). The signed summands matter here because an individual $m$ need not be positive. The source interval test also handles this by checking each denominator from below before summing.

## Domain and pole transfer

Inside the original strip $\Re\zeta>0$. Off the slits $\Re a>0$ by continuation, because a crossing to purely imaginary $a$ would force $\zeta$ real in $(0,1]$. For $X\pm iV$ inside the removed regions, $P$ increases when $X$ decreases at fixed $V>0$, so $|\zeta|^4=1-PV^2\le1$. Also $Q\ge1-.55^2>.69$ and $|a|<.6$. Thus $\zeta=\sqrt{1+a^2}$ takes its positive-real-part branch there. The inner root of the sine equation gives a unique upper preimage, as in [the topology audit](../../a59/README.md#topology). The two sides have different preimages away from $X=0$, since the only ambiguity of the inverse is $a\mapsto-a$. The analytic inverse has order two at the tip and is regular elsewhere on these closed pieces. This removes the positive-real-part poles with their neighborhoods. The deleted regions stay above absolute height $Y_0$ and do not meet the central connectors. This argument uses the tested $P>0$, so it permits the increased initial ratio $.7744$.

Partial fractions with $a=X+iV$ give the pair's real part $X\sum_\pm S_\pm/(S_\pm^2+4T^2(V\pm B)^2)$. In the retained strip $\Re U$ is nonnegative on the new boundaries by $\Re j\ge0$ and the verified positivity of $J$. The upper bound $c/A$ follows from the cost comparison below. On the other boundaries the assertions follow directly. At infinity $a^2\to-1$ and the extra terms have real parts tending uniformly to zero. This proves $0\le\Re U\le c/A$ there by harmonic comparison. On the small extension left of zero there is no negative-real-part pole. For heights through 1.5 the bound $|a|>7$ suffices. Higher up $|\Im a|\ge1$ by the tangent bound, giving $(|\Im a|-B)^2>T^2$. The real part is nonpositive on this extension. In fact reflection gives $\Re U(-s+iy)=-\Re U(s+iy)$ wherever the extension is used. The reflected points stay in the retained strip because $X/Q$ increases with $X$ in the deleted regions, so the interior offset $|u|$ is also below $.04$.

For $\lambda=T\pm iB$ the summand $a/(a^2-\lambda^2)$ is $vR/(1-(1+\lambda^2)v^2)$ in the notation of the source. Its derivative in $v$ is
$$
 \frac{1-(1-\lambda^2)v^2}{R(1-(1+\lambda^2)v^2)^2}.
$$
It is analytic at $v=0$ with derivative one, explaining $1+4\sum d=1.106505369520$ after the $j$ term is included. For real $v$, $v^2<e=6\cdot10^{-6}$, the numerator has modulus at most one by $\Re(1-\lambda^2)>1$ and $|1-\lambda^2|<1.345$. The derivative differs from one by at most
$$
 \frac{e(1.345+(1+e)^2+2+e)}{(1-e)^{5/2}}<.001 .
$$
This follows by bounding $|R-1|\le e$ and expanding the squared denominator. Together with the cosine factor this gives the original sign and $|U'|\le b$ on the real axis. The near-right derivative from $j$ alone is sufficient since $\cos(.0001\pi)/1.106505369520>.9$. The complex-height estimates $60b,3b$ and the central $|U|<.0012$ check directly with $A>412$. At larger heights only $\Re U$ is used. Therefore the descent proof applies to the retained region.

## Geometry and curvature

We have $\pi(Y-Y_0)\ge-\log|\zeta|\ge PV^2(1+PV^2/2)/4$ and $\pi|u|\le XV/(.99999Q)$. The second follows since $\arctan(a\tan x)\ge ax$ on $0\le x<\pi/2$ for $a\in[0,1]$. The polynomial tests give $Y-Y_0\ge.256|u|$. The rational angle change at fixed height is at least $.05u^2$ by differentiating in $u^2$. The correction from $(1+\xi)/(1-\xi)$ is even and costs less than $.013u^2$. The midline ratio derivative still exceeds one, by $x_Y<2.42$ and
$$
 x_Y'=\frac{1+t^2-\pi(2Y^2+1/2)t}{(1-2Yt)^2}
 \ge1-\pi(2Y_0^2+1/2)e^{-\pi Y_0}.
$$
The first-quadrant argument bound follows from $2T_* /(1-T_*^2)<1/(2.4^2+.54^2)$ with $T_*=.001213$.

For $E(u)=\log|z-i|-\Re D(W)$ the reflection identities make $E$ even. Subtract the linear terms in the two logarithms and in $D(W)+\log(W-1)$ as in the paired proof. The remaining linear real part is $2t\cos(\pi u)/\pi$. For $q=(2W-1)\xi$ use
$$
 |(\log(1+q)-q)''|\le |q q''|/(1-|q|)+|q'|^2/(1-|q|)^2 .
$$
For $-\log(1-\xi)-\xi$ use the full sum bounded by $2\pi^2T_*^2/(1-T_*)^2$. The remaining derivative from $D$ is $2i\pi W\xi^3/(1-\xi^2)$, whose derivative is bounded by $2\pi T_*^3(1+3\pi\cdot2.5)/(1-T_*^2)^2$. I get $|E''|<.008576196$, confirming the $.0045u^2$ loss.

## A single height suffices for the modulus bound

The derivative from $W/(W-1)$ is the sum of $s/(s^2+Y^2)$ at $s=1/2\pm u$. Concavity in $s$ gives the upper bound $1/(Y^2+1/4)$. Its lower bound $1/(Y^2+.54^2)$ exceeds $2\pi t/(1-t^2)$ here. The other derivative is
$$
 \Re\frac{2i\pi\xi}{1-\xi^2}
 =-\frac{2\pi t(1+t^2)\cos(\pi u)}{|1-\xi^2|^2}
 \le -6.21t
$$
by $|1-\xi^2|\le1+t^2$. This gives the claimed bounds on $|\log\sigma|$, including the two-sided annulus.

Set $q=Y^2+1/4$, $e=.04^2$, $t=e^{-\pi Y}$ where the exponential has the usual natural base. The coefficient bounding $|\sigma-1|/(|u||z-i|)$ is
$$
 L(Y)=1.00001(1/q-6.21t)\sqrt{q+e}\frac{\sqrt{1+t^2}}{1-5t}.
$$
All factors are positive. For the middle product,
$$
 \frac{\partial_Y[(1/q-6.21t)\sqrt{q+e}]}{\sqrt{q+e}}
 =-\frac{2Y}{q^2}+6.21\pi t+\frac{Y(1/q-6.21t)}{q+e}
 \le-\frac Y{q^2}+6.21\pi t<0
$$
since $Y_0/6.01^2>6.21\pi T_*$. The remaining $Y$-dependent factor also decreases. The one-point check is $L(Y_0)<.441753767$. This is independent of the source mesh and confirms the claimed $.4425$. The identity $2(\sigma-\Im z)=|z-i|^2-(\sigma-1)^2$ gives the stated $\gamma$ using $\log(1-s)\ge-s/(1-s)$.

For the other saving, first bound $1/\sqrt{1+\tanh^2(\pi Y)\tan^2 x}$ from above by $1/\sqrt{1+.99999^2x^2}$ for $x=\pi|u|$. Applying the quadratic Taylor bound to this latter argument justifies the negative fourth-order term in the credit. Together with $\sqrt{1-y}\ge1-y$ on $[0,1]$ this gives
$$
 A/\cosh(\pi Y)-\Re\zeta\ge .410399\,x^2.
$$
Using just $.4x^2$ and $A<413$ I obtain $(\gamma A/c-.4\pi^2)/(.99999\pi)^2<13.319032$. Thus multiplying the tested $J$ inequality by $X$ gives the required real-part budget. At $X=0$, $u=0$ and no division by $X$ is needed.

## Packet slope and final range

The [earlier audit](../new/audit.md#update-on-the-shallower-slope) checks the relaxation to $1.23$. I rederived the signs. For $r=1-\sigma>0$, $D_0=2.033$, $R_D=\sqrt{1+D^2}$,
$$
 \begin{aligned}
 2\delta &\ge r(1.23\sigma+1-D_0-r/2)>0,\qquad \gamma_{\rm packet}\ge\delta,\\
 4(h-h_0)&=\sigma(D+R_D)-D_0-R_{D_0}+1-\sigma^2\\
 &\ge r\big(.99\cdot1.897\cdot1.23-D_0-R_{D_0}+2-.01\big)>.0013447r .
 \end{aligned}
$$
Also $g\le g_0$. Holding the center and $g$ fixed, increasing $h$ decreases the multiplier $(\kappa/h)^m$, increases the cutoff $p(h/\kappa)^2$ and decreases each summand. Replace $h$ by $h_0$, yielding $\kappa'=h_0+g\le\kappa_0<2$. The cap exponents in [the packet proof](../../a37/improve/README.md#long-intervals-and-residual-transfer) remain valid since $\log\kappa-p h_0^2/\kappa$ increases, $-I_-(\kappa x)$ is nondecreasing and the last exponent stays constant. This argument never assumes a uniform comparison of the radial sums while decreasing $\kappa$ alone. The bound is uniform over centers, including the actual shifted center, and covers the infinite tail $C=0$. Above unit modulus the old comparison applies. On the new detours $1.23\cdot.208=.25584<.256$.

Joint normalization gives $M=1$, and the packet plus diagonal costs at most $61<m^2$. The detour length bound is $.3(.55+2\cdot.25195)<.32$ per arc. The eight arc and bank costs, high energies and subtracted term fit the original boundary allowance since
$$
 10m^2e^{-m(.04-1.44\sqrt b)b^{3/2}}<.001 b .
$$
At $m=10^{12}$ the exponent magnitude exceeds both the necessary logarithmic bound and two, so this persists. The conditions $1.36\cdot10^{-6}<b<7\cdot10^{-6}$, $(2/\pi)(1-b)>.6366$ and $mb^2>4.45$ hold. The remaining crossing estimates depend only on the already verified derivative and range conditions. The gain increases with $m$ since $(3.35+\log(\tau)/2)/\tau$ decreases for $\tau>4.45$. [scalars.py](scalars.py) verifies both sides of the rounding interval for every table entry, the absolute exponent bounds, and the scalar estimates above using [integer enclosures](../product/README.md) in units $10^{-40}$. See [scalars.log](scalars.log).

## Replay

From the repository root with python-flint installed, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for check in polygon scalars
do
  taskset -c 11 venv/bin/python -B sprint/a52/shallow/$check.py || exit 1
done
~~~

The polynomial tests use only integer operations. The directed tests accompany a mathematical audit and do not formally verify the proof.
