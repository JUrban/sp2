# Detours on both sides of each slit

The [one-sided construction](../../a14/bend.md) suggests moving the contour off the unit circle near the tip of a slit. Here we make a symmetric excursion on **both** banks, using the [two-sided packet estimate](packet.md) and four pairs of poles in a common coordinate. The extra derivative at zero increases the saving in the [effective crossing theorem](../exponent/low.md). We give exact decimal data. [bank.py](bank.py) checks the scalar enclosures in Arb, including the whole detour, with [output](bank.log).

## Theorem

For the unrestricted density $\Delta_n$ of equal balls, put $m=n/2$ and $\beta=\frac12\log_2(2\pi/e)$. Then
$$
 -\frac{\log_2\Delta_n}n\ \ge\ \beta+
 \begin{cases}
 1.73963\cdot10^{-6} & (n\ge 2\cdot10^{14}),\\
 1.76087\cdot10^{-6} & (n\ge 2\cdot10^{15}),\\
 1.76330\cdot10^{-6} & (n\ge 2\cdot10^{16}).
 \end{cases}
$$
Use the strongest applicable row. With classical spherical-code bounds alone as input to the packet estimate the three gains are $1.59454,1.61743,1.62005$ in units of $10^{-6}$. The finite weighted Gaussian inequality in the effective crossing theorem holds with the corresponding parameters below.

Use the notation of that theorem, including $Z,D,H,W,h,U$ and the small parameter $\rho=\sqrt b$. In this note we denote the window by $\mathcal W$, the modulus of $Z$ by $\sigma$ and the packet ratio by $D_{\rm pkt}$. Choose $(Y_0,c,D_0)=(2.17363,.3129091,2.070)$ for the first version or $(2.18727,.3130743,2.084)$ for the classical version. Then
$$
 A=\cosh(\pi Y_0)\in(461,483),\qquad c<C_-(Y_0),\qquad
 D_{\rm pkt}(Z(1/2+iY_0))>D_0
$$
by [the midline identities](../../a41/slit.md). Use the same functions, parameters and normalization throughout the effective crossing proof except for the following changes to the tilt and contours.

## Tilt and domain

Set
$$
 v=\sin(\pi w)/A,\quad R=\sqrt{1-v^2},\quad
 j=\frac v{1+R},\quad a=\frac Rv,\quad \zeta=1/v .
$$
Use the principal square root with the usual two bank values. Then $j=\zeta-a$, $a^2=\zeta^2-1$. Use the four exact triples $(B,d_B,r_B)$
$$
 (.042,.000111,.024),\quad (.0985,.000961,.057),\quad
 (.2481,.01618,.14),\quad (.4699,.000767,.042).
$$
Define
$$
 U(w)=\frac cA\left(j+\sum_B d_B\left(\frac1{a-iB}+\frac1{a+iB}\right)\right),
 \quad b=U'(0)=\frac{\pi c}{2A^2}\left(1+4\sum_B d_B\right).
$$
The new factor multiplying the old slope is $1.072076$. In particular $1.36\cdot10^{-6}<b<7\cdot10^{-6}$ still holds.

In $0<\Re w<1$ off the slits we have $\Re a>0$ by continuation from the real segment. Indeed $\Re\zeta>0$ and $a^2$ cannot be real nonpositive off the slits. On the left extension $-2b\le\Re w<0$ the sign of $\Re a$ is negative. At the two edges 0 and 1 we have $\Re a=0$ away from the poles of $a$, which give only removable singularities of $U$. The upper slit maps to $a=\pm i V$, $0\le V<1$.

Cut out $0\le X\le X(V)$ for $a=X\pm iV$ along the upper slit, where $X(V)$ is linear between the following successive vertices $(V,X)$:
$$
 (0,0),\ (.15,.108),\ (.24,.168),\ (.29,.194),\
 (.37,.121),\ (.45,.063),\ (.55,0).
$$
Make the conjugate cuts at the lower slit. In these regions the inverse $\zeta=\sqrt{1+a^2}$ has positive real part, $\Re v>0$ and $|Av|>1$. The upper preimage of $Av$ under $\sin(\pi w)$ is unique in the strip. For example $e^{i\pi w}$ is the unique root of $\xi^2-2iAv\xi-1=0$ of modulus below 1. The sign of $\Re v$ puts that root in the upper half disk. This also proves the local inverse is analytic, including up to the detour boundary in $a$. The two poles for each $B$ are removed at each slit. The distance on the new boundary in $a$ to $\pm iB$ is at least $r_B$ by the directed check on each segment and $.55-B>r_B$ on the retained banks. On the original vertical edges $|\Im a|\ge1$. On the extension to $\Re w\in[-2b,0)$ and $|\Im w|\ge1.5$ we have $|\tan(\pi\Re w)|<.00005<\tanh(\pi|\Im w|)$, so $\Re\zeta^2\le0$ there and again $|\Im a|\ge1$. At smaller heights $|v|<56/461$ and $|a|\ge\sqrt{(461/56)^2-1}>8$, more than enough to bound the distances. At infinite height $a$ tends to one of $\pm i$. Thus the maximum modulus principle and $|j|\le1$ give
$$
 |U|\le\frac cA(1+2\sum_B d_B/r_B)<.0012 .
$$
The real part of $j$ has the sign of $\Re v$ by $v=2j/(1+j^2)$. Consequently $\Re U$ vanishes on the original verticals and is nonpositive to the left.

## Detour geometry

Write $w=1/2-u+iY$ on either new upper boundary, $W=1-\bar w=1/2+u+iY$ and $z=Z(W)$. For $X=X(V)$ set $Q=1+X^2-V^2$, $r=X/V$ by continuity at zero, and $P=2(1-r^2)-V^2(1+r^2)^2$. The scalar check verifies
$$
 Q>.69,\qquad P(1+PV^2/2)Q\cdot .99999>4\cdot .31r,\qquad
 \frac{XV}{\pi Q\cdot .99999}<.04 .
 \tag{1}
$$
In particular $P>0$ since $r\le.72$, $V\le.55$. We have
$$
 |\zeta|^4=1-PV^2,\quad |\zeta|^2\ge Q,\quad
 \cosh^2(\pi Y)=A^2/|\zeta|^2+\sin^2(\pi u).
$$
Hence $Y\ge Y_0$, $\tanh(\pi Y)>.99999$ and $Y<2.4$ by integration of the logarithmic derivative of $\cosh$. Further
$$
 \pi(Y-Y_0)\ge-\log|\zeta|\ge PV^2(1+PV^2/2)/4,\qquad
 \pi|u|\le\frac{XV}{Q\cdot .99999}.
$$
Indeed $|\arg\zeta|=\tfrac12\arctan(2XV/Q)=\arctan(\tanh(\pi Y)\tan(\pi|u|))\ge .99999\pi|u|$ by concavity of arctangent on the positive half-line. Thus $|u|<.04$ and $Y-Y_0\ge .31|u|$.

## Packet ratio and cost

On $2.1736\le Y\le2.4$, $|u|\le.04$, write $\xi=e^{i\pi W}$ and $t=e^{-\pi Y}<t_*:=.0011$. Then
$$
 z=i\frac W{W-1}\frac{1+\xi}{1-\xi},\qquad
 z-i=i\frac{1+(2W-1)\xi}{(W-1)(1-\xi)},\qquad
 (D(W)+\log(W-1))'=\frac{2i\pi W\xi}{1-\xi^2}.
$$
As in [the one-sided calculation](../../a14/bend.md), the argument of $z$ is
$$
 \frac\pi2-\arctan\frac{Y}{Y^2-1/4+u^2}+\arg\frac{1+\xi}{1-\xi}.
$$
It lies between 0 and $\pi/2$. The first two terms increase by at least $.05u^2$ from zero displacement by differentiation in $u^2$. The even last term changes by at most $\pi^2t_*(1+t_*^2)u^2/(1-t_*^2)^2<.012u^2$ by two derivatives. The midline ratio $x-1/(4x)$ with $x=(Y+t/2)/(1-2Yt)$ has derivative greater than one on this range. Indeed $x<2.42$ and $x'\ge1-\pi(2Y^2+1/2)t$, whose lower bound increases here. Hence on our detours $D_{\rm pkt}(z)\ge D_0+.31|u|$.

The $u$ derivative of $\log\sigma$ is between 0 and $(Y^2+1/4)^{-1}<.202$. For $|W/(W-1)|$ the logarithmic derivative sums $s/(s^2+Y^2)$ at $s=1/2\pm u$. This function is concave in the indicated range, and the sum is at least $(Y^2+.54^2)^{-1}$. The remaining term $\Re(2i\pi\xi/(1-\xi^2))$ is negative and has magnitude below $.007$. Since $\sigma=1$ at $u=0$, we have $.99<\sigma<1.01$ and $(1-\sigma)_+\le .202|u|$. As $1.53\cdot .202<.31$, the [two-sided packet estimate](packet.md) applies.

Write $E(u)=\log|z-i|-\Re D(W)$. This is even by $Z(1-\bar W)=1/\bar z$ and the reflection identity for $D$. To control the second derivative, use
$$
 E(u)=\Re\left(\log(1+(2W-1)\xi)-\log(1-\xi)-D(W)-\log(W-1)\right).
$$
Keep the linear terms in $\xi$, using $2\xi(W+i/\pi)$ for $D(W)+\log(W-1)$ up to a constant and a remainder with derivative $2i\pi W\xi^3/(1-\xi^2)$. The real linear contribution is $2t\cos(\pi u)/\pi$. With $T=t_*$, $|W|<2.5$ and $|2W-1|<5$, differentiating the remainders gives
$$
 |E''(u)|\le 2\pi T+
 \frac{(5\pi^2+4\pi)5T^2}{1-5T}
 +\left(\frac{(5\pi+2)T}{1-5T}\right)^2
 +\frac{2\pi^2T^2}{(1-T)^2}
 +\frac{2\pi T^3(1+3\pi\cdot2.5)}{(1-T^2)^2}<.008 .
$$
For the change of modulus,
$$
 \frac{|z-i|}{\sqrt\sigma}=
 \frac{|1+(2W-1)\xi|}{\sqrt{|W(W-1)(1-\xi^2)|}},\qquad
 \frac{|\sigma-1|}{\sqrt\sigma}=2\sinh(|\log\sigma|/2).
$$
Using $|W(W-1)|\le Y^2+1/4+u^2$ yields
$$
 \frac{|\sigma-1|}{|z-i|}\le
 \frac{1.00001\sqrt{(Y^2+1/4+.04^2)(1+T^2)}}{(1-5T)(Y^2+1/4)}
 |u|<.451|u|
$$
for $u\ne0$, by evaluation at the lower end in $Y$. Since $2(\sigma-\Im z)=|z-i|^2-(\sigma-1)^2$, we obtain
$$
 \tfrac12\log(2(\sigma-\Im z))-\Re D(W)
 \ge E(0)-.106u^2\ge c/\cosh(\pi Y)-.106u^2 .
 \tag{2}
$$
The last step is the [straight bank inequality](../../a41/slit.md). Here $2(\sigma-\Im z)<1$ by the explicit expression for $z-i$.

## Fitting the detours

Since $\Re\zeta=A\cosh(\pi Y)\cos(\pi u)/(\cosh^2(\pi Y)-\sin^2(\pi u))\le A/\cosh(\pi Y)$, rationalization gives $\Re j\le A/\cosh(\pi Y)-X$. The directed check verifies
$$
 \sum_B d_B\left(\frac1{X^2+(V-B)^2}+\frac1{X^2+(V+B)^2}\right)
   +16.8\,\frac{X V^2}{Q^2}<.99999 .
 \tag{3}
$$
Since $.106 A/(c(\pi\cdot .99999)^2)<16.8$, multiplying (3) by $X$ and using (1) gives $\Re U\le c/\cosh(\pi Y)-.106u^2$. The new rational terms have zero real part on the straight banks, and conjugation gives the lower slit estimates.

The check subdivides each linear segment in the real parameter $V$, keeping $r=.72$ exact on the first segment to remove the quotient at the origin. A cell is accepted only if all of (1), (3) and the four lower distance bounds are proved by outward arithmetic. The replay accepted 683 intervals.

## Transfer through the effective crossing argument

For full detail on which bounds on $U$ are used, see the [descent proof](../../a41/slit.md) and [crossing proof](../exponent/low.md). We verify those bounds here. The function is real on the real axis and odd near zero. The $v$ derivatives of $j$ and of the $B$ pair are respectively
$$
 \frac1{R(1+R)},\qquad
 \frac{2(1-(1+B^2)v^2)}{R(1-(1-B^2)v^2)^2}.
$$
Both are positive for real $|v|\le1/A$ and their ratios to the values at zero are bounded there by $(1-v^2)^{-3}$. Since $|\cos(\pi s)|\le 1-\sin^2(\pi s)/2\le (1-v^2)^3$, we get $|U'(s)|\le b$ and its sign is that of $\cos(\pi s)$. For $1-s\le.0001$ we have $-U'(s)\ge.9b$, already from the $j$ part. At absolute heights at most $1.5$ use $|v|^2\le e=(56/461)^2$ and both ratios in modulus are at most $(1+1.25 e)/(1-e)^{5/2}$. Multiplying by $|\cos(\pi w)|$ gives $|U'|\le60 b$, and at absolute heights at most $.51$ gives $|U'|\le3b$. Cauchy's estimates therefore give all the same local constants. The larger-height estimates use $|U|<.0012$ and the real-part signs on the vertical edges. For the central derivative estimate on disks of radius $.05$ up to height $1.9$, both formulas are regular with the same bound on $U$ by reflection across the edges. All low-energy deformations stay below the detours. The vertical descent is needed on the retained domain, where its large-height estimates remain valid without crossing the removed pieces.

By normalization the packet bound has $M=1$ and the gap exceeds $.6366$. It gives $[2(\sigma-\Im z)]^{m/2}|f(Z(1-w))|\le10^4+1\le m^2$ by conjugation and subtraction of the diagonal. By (2) and (3), the exponent contributed by $\Re D(1-w)+\Re U(w)$ is exactly covered. The rational penalty has nonpositive real part, and the linear one contributes at most $-.46\cdot2.2 b^{3/2}$. Thus $|H/\mathcal W|\le m^2 e^{-m b^{3/2}}$ on the new detours, with the original stronger bound on the straight portions. Their lengths are harmless. Indeed $|dw/da|=|a\tan(\pi w)|/(\pi|1+a^2|)<.3$ by $|a|<.6$, $Q>.69$, and the polygonal length in $a$ per detour is at most $.55+2\cdot.194$. Thus each integral against $|\mathcal W|\,|dw|/(2\pi)$ costs less than one unit. The reconstruction pole stays at distance greater than one there. In the bound for all right and slit integrals use $10m^2$ in place of $6m^2$ in $6m^2 e^{-m(.2 b^{3/2}-b^2)}<.01b$, which preserves the strict inequality. Endpoints are bounded and permit the same limiting contour.

These are all changes in the effective crossing theorem. The remaining real and contour estimates depend on $b$ through its stated range alone. Thus the finite weighted inequality holds with
$$
 \tau=mb^2,\qquad \eta=5.2\sqrt b+650b+(5+\tfrac12\log\tau)/\tau,\qquad
 q_0=\tfrac2\pi(1-(1-\eta)b)
$$
and the density exponent gains $(1-\eta)b/(2\log 2)$. This increases with $m$. The lower endpoints of the three ranges give the stated constants.
