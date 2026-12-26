# Slit banks and vertical descent down to height 2

Use the notation of the [slit proof](../a14/slit.md), including the exact midline formula, with $Y_0\ge2$. Put
$$
 A=\cosh(\pi Y_0),\quad b=\frac{\pi c}{2A^2},\quad \rho=\sqrt b,\quad d=2b,
 \qquad 0<c\le1/\pi .
$$
Thus $A>267$, $b<7\cdot10^{-6}$ and $\rho<.00265$. We use the [revised finite tilt](../a32/improvements.md) with $0\le\lambda\le.009$,
$$
 U(w)=\frac cA\frac{\sin(\pi w)/A}{1+\sqrt{1-(\sin(\pi w)/A)^2}},
 \quad z=w+d,\qquad h(w)=U(w)-\lambda b z-5.1 b^2\frac{z}{1.7\rho+z}.
$$
Write $F=D+h$, $F_x=F-xZ$, $X=F'/Z'$, $p=2/\pi$, $T=1/p$.
All statements about the cut strip $-d\le\Re w\le1$ include either bank value. The scalar checks are in [check.py](check.py).

## Sharp bank coefficient for this $U$

Write $t=e^{-\pi Y}$, $w=1/2+iY$ and
$$
 C(Y)=\cosh(\pi Y)\left(\log|Z(w)-i|-\Re D(w)\right).
$$
For $Y\ge2$ the function $C$ is strictly increasing with limit $1/\pi$. Therefore the condition for $\Re U$ alone to fit the [bank budget](../a14/optimal.md) is exactly $c\le C(Y_0)$. A sufficient explicit choice is
$$
 c\le C_-(Y_0),\qquad
 C_-(Y)=(1+t^2)\left(\frac1\pi-\frac{Y+1/(3\pi)}3t^2
 -\frac{\log(1+t^2)}{4t}+\frac{\log(1-2Yt)}{2t}+Y\right).
$$
Under the normalized [packet estimate (3)](../a15/slit.md), on all four banks this gives
$$
 |H/W|\le m^2 e^{-m\lambda b/2}.
$$
Indeed $\Re U=c/\cosh(\pi Y)$ there, the rational summand has nonpositive real part and the linear one contributes $-\lambda b(1/2+d)$. Conjugation gives the lower slit estimate.

To verify the claims, the exact formula in the bank budget proof gives
$$
 \frac{C(Y)}{\cosh(\pi Y)}
 =\int_Y^\infty \frac{2\pi u e^{-\pi u}}{1+e^{-2\pi u}}\,du
 -\tfrac12\log(1+t^2)+\log(1-2Yt).
$$
Using $1-r\le1/(1+r)\le1-r+r^2$ yields
$$
 0\le C(Y)-C_-(Y)\le(1+t^2)(Y+1/(5\pi))t^4/5<5.1\cdot10^{-12}.
$$
Also $C(Y)\ge1/\pi-1.08Y^2t>0$. Indeed in $C_-$ use $\log(1-q)\ge-q-q^2/(2(1-q))$ for $0\le q<1$ and $\log(1+t^2)\le t^2$, then
$$
 \frac1{1-2Yt}+\frac1{4Y^2}+\frac{(Y+1/\pi)t}{Y^2}<1.08
$$
by monotonicity from $Y=2$. Differentiation gives
$$
 (1-2Yt) C'(Y)=\pi (1-2Yt)\frac{1-t^2}{1+t^2} C(Y)
 -1-t^2+\pi(2Y^2+1/2)t
 \ge (.92\pi Y^2-2Y+\pi/2-3t)t>0 .
$$
The limit follows from the same formulas. For reducing a packet threshold to a single height, $x_Y=(Y+t/2)/(1-2Yt)$ has
$$
 (1-2Yt)^2 x_Y'=1+t^2-\pi(2Y^2+1/2)t>0.
$$
Hence $\Im Z(w)/\Re Z(w)=x_Y-1/(4x_Y)$ increases throughout this range.

| $Y_0$ | Admissible $c$ | Lower bound on the ratio |
|---:|---:|---:|
| 2 | .31033448 | 1.89198 |
| 2.1055 | .31200836 | 2.00009 |
| 2.2238 | .31349395 | 2.121510 |
| 2.23694 | .31363701 | 2.135004 |
| 2.4 | .31511025 | 2.30251 |
| 2.4949 | .31575254 | 2.400018 |
| 2.49543 | .31575576 | 2.400563 |
| 2.49545 | .31575588 | 2.400583 |
| 2.4959 | .31575861 | 2.401046 |
| 2.496 | .31575921 | 2.401148 |
| 2.5 | .31578333 | 2.405258 |
| 3.082 | .31770168 | 3.002132 |
| 3.7 | .31818512 | 3.632686 |

## Central rectangle and tails

Move just the central part of each low-energy integral, with horizontal connectors at heights $\pm1.9$. For any $0\le x\le p$, any real $-d\le s\le1$, and $w$ in the strip,
$$
 |F_x'(w)|\le16\quad(|\Im w|\le1.9),\qquad
 \Re F_x(w)\le F_x(s)-.2\quad(|\Im w|\ge1.9).
$$
By the square root formula $|U|\le c/A<.0012$ everywhere it is defined. The central derivative bound follows by Cauchy with radius $.05$ for $U$, the rational derivative bound $3\rho b$, and $|D'|\le7$, $|Z'|\le8$ from the [strip estimates](../a12/descent.md).

On the real segment $D\ge0$ by $D'=PZ'$, with $P(s)=s/Z(s)$, and $D-pZ$ decreases to $\log T-1$. Also $h(s)\ge-2b^2-\lambda b(1+d)-5.1b^2>-10^{-6}$ since $|U'(s)|\le b$ as verified below. By linear interpolation in $x$,
$$
 F_x(s)\ge-10^{-6}+(\log T-1)x/p.
$$
At $y=|\Im w|\ge1.9$, integrate $D'=1/(1-w)-\pi w/\sin(\pi w)$ horizontally from the right, where $\Re D\le-\log y$. Since the first summand has nonnegative real part,
$$
 \Re F(w)\le-\log y+1.0001\,\pi\sqrt{1+y^2}/\sinh(\pi y)+.0012 .
$$
This decreasing bound is below $-.60$ at $1.9$ and below $-.77$ at $2.2$. For $1.9\le y\le2.2$ use $\Re Z(w)\ge y/(1+y^2)-8d>.35$, by the value at $iy$, the sign of $\Re Z'$ to its right, and $|Z'|\le8$ to its left. For $y\ge2.2$ the sign $\Re Z(w)>0$ suffices. To see the sign also at $\Re w=-a$, $0\le a\le d$, use
$$
 \Re Z(-a+iy)=\frac{(a(1+a)+y^2)\sin(\pi a)+y\sinh(\pi y)}
 {((1+a)^2+y^2)(\cosh(\pi y)-\cos(\pi a))}.
$$
Comparison at $x=0,p$ now proves the tail claim.

## Vertical descent and curvature

Let $-d\le s\le1$, $v=1-s$ and $x=X(s)$. Then
$$
 \begin{aligned}
 F_x(s)-\Re F_x(s+iy)&\ge(v/2000+b/20)\min(y^2,1) &&(y\in\mathbb R),\\
 F_x(s)-\Re F_x(s+iy)&\ge(.1v+b/20)y^2 &&(|y|\le.001),\\
 Z'(s)X'(s)=F_x''(s)&\ge .2v+b/10 .
 \end{aligned}
$$
In particular $X$ increases strictly. If $v\ge.6\rho$ and $x\ge0$, then also
$$
 F_x''(s)\le2.5v,\qquad
 |F_x'''(s+iy)|\le400\qquad (|y|\le.001).
$$

### Unperturbed estimates

Write $H_0(y)$ for the drop with $F_x$ replaced by $D-P(s)Z$. We use the [unperturbed argument](../a12/descent.md#unperturbed-drop), strengthening its estimate for $\Re Z'$. On $0\le s\le1$, $y>0$ the drop is nondecreasing. Up to height one,
$$
 H_0'(y)\ge\Im P(s+iy)\Re Z'(s+iy)\ge.4vy\Re Z'(s+iy).
$$
On both vertical edges up to absolute height one $\Re Z'\ge.159$, using $p/(1+y^2)^2$ on the left and $T/\cosh^2(Ty)$ on the right. Harmonic comparison with the function vanishing on the horizontal edges gives
$$
 \Re Z'(s+iy)\ge.159\cos(\pi y/2)\frac{\cosh(\pi(s-1/2)/2)}{\cosh(\pi/4)}.
$$
Since $\int_0^1 u\cos(\pi u/2)\,du=2/\pi-4/\pi^2$, scaling $y$ down from 1 gives
$$
 H_0(y)\ge.011v\min(y^2,1).
$$
For $|y|\le.001$, $\Re Z'\ge p-.038$ by $|Z''|\le38$, so $H_0(y)\ge.119v y^2$. Both bounds hold as well for $-d\le s<0$, using $H_0'(y)\ge y/(1+y^2)-164d y$ on $[0,1]$ and $H_0(y)\ge(\log 2)/2-26d$ above it from the same argument.

For $v\le.13$ and $y\ge1$ we further have $H_0(y)\ge1/18-3v^2>.0048$. Indeed at $s=1$, $y=1$ the drop is at least $1/18$ by the [endpoint comparison](../a12/descent.md#tail-bound-independent-of-the-curvature). The loss at $s=1-v$ is at most
$$
 (p-P(s))\Re Z(1+i)+\int_s^1\Im P(r+i)\Im Z'(r+i)\,dr
 \le v^2+\int_s^1 4(1-r)\,dr .
$$
Here $\Im P(r+i)\le2(1-r)$ as in that proof, while differentiating $Z(w)=w\cot(Tw)/(1-w)$ gives $|Z'(r+i)|\le\coth T+\sqrt2 T/\sinh^2 T<2$.

### Tilt estimates and assembly

Write $R=\sqrt{1-(\sin(\pi w)/A)^2}$. Then
$$
 U'(w)=\frac{2b\cos(\pi w)}{R(1+R)} .
$$
Thus $|U'(s)|\le b$ on the real axis, since $|\cos(\pi s)|\le1-\sin^2(\pi s)/2\le R^2\le R(1+R)/2$. The rational term in $h$ has first three derivatives bounded in modulus by $3\rho b$, $4b$, $7\rho$, respectively. For $s\ge1/2$ its first derivative has magnitude at most $35\rho b^2$. By the sign of $U'(s)$ on each half this gives $|h'(s)|\le1.01 b$, with $h'(s)\le0$ on $[1/2,1]$.

Up to absolute height $1.5$, both complex trigonometric functions in $U'$ and $R$ have modulus below 56. Hence $\Re R\ge\sqrt{1-(56/267)^2}>.977$ and $|U'|\le60b$. Cauchy's estimates on disks of radius $.5$ give
$$
 |U'''|\le500b\quad(|\Im w|\le1).
$$
For $|\Im w|\le.01$ the same disks have $|U'|\le3b$ by $\cosh(.51\pi)<2.6$ in the derivative formula, giving $|U''|\le6b$ and $|U'''|\le24b$.

Along each vertical the linear summand in $h$ has constant real part and the rational one has nonincreasing real part for $y\ge0$. Since $\Re U$ vanishes along the right edge, integration horizontally gives $|\partial_y^2\Re U(s+iy)|\le500bv$ up to height one. The additional drop from the energy adjustment is
$$
 -\frac{h'(s)}{Z'(s)}V_s(y),\qquad V_s(y)=Z(s)-\Re Z(s+iy).
$$
For $s\ge1/2$ this is nonnegative by the signs of $Z'$. For $s<1/2$ it costs at most $77bv y^2$ since $|V_s(y)|\le19y^2$, $Z'(s)\ge1/2$, and $v>1/2$. Thus the total loss up to height one is at most $327bv y^2$. For $v\ge10^{-4}$ this already gives both required drop bounds up to height one. For $v\le10^{-4}$ use also $-h'(s)\ge-U'(s)\ge.9b$ and $V_s(y)\ge.15y^2$ on this range from the [right-edge estimate](../a12/poisson.md#proof). Since $Z'(s)<2$, the extra drop exceeds $.05by^2$ for $y\ne0$.

At all greater heights the total loss is below $.0013$, since $|U|<.0012$, $|U(s)|\le b$, $|V_s|\le6$ and $|h'(s)|/Z'(s)\le2.02b$. For $v\ge.13$, $.011v-.0013>v/2000+b/20$. For $v\le.13$ use the bound $.0048$ instead. Conjugation completes the proof of descent, including on both banks. Passing to the limit at height zero gives the curvature lower bound.

For the upper bound when $s\ge0$ use
$$
 F_x''(s)=P'(s)Z'(s)+h''(s)-h'(s)Z''(s)/Z'(s)
 \le T P'(s)+87b.
$$
With $a=Tv$, $P'(s)=a+(a\cot a-1)\cot a\le a$. If $v\ge.02$ this suffices since $87b/.02<2.5-T^2$. For $.6\rho\le v\le.02$ we have $1-a\cot a=\int_0^a t\sin t\,dt/\sin a\ge.33a^2$ and $\cot a\ge.99/a$. Thus $P'(s)\le.7a$ and $.7T^2+87\rho/.6<2.5$. For $s<0$, $0\le x\le2.02b$, so $F_x''(s)\le1+176b+10b+38\cdot2.02b<2.5v$. The third derivative bound follows from $|D'''|\le88$, $|Z'''|\le300$, $x\le p$, $|h'''|\le24b+7\rho$ at these heights, and $X(1)\le p$.

These calculations replace the bank and descent inequalities of the [localized finite proof](../lead/exponent/finite.md). Its central height $3.5$ can everywhere be changed to $1.9$, retaining the same $.13$ tail margin and all stated local drop and derivative constants. The displaced left edge, real minimum, high-energy cutoff and finite reconstruction require their own estimates at larger $b$.

## Other rational terms

The conclusions about bank bounds, central shifts, vertical descent and curvature hold as stated if the rational term is replaced by $-K b^2 z/(u\rho+z)$ for
$$
 0\le K\le10,\qquad .1\le u\le5,\qquad 6K/u^3\le45000.
$$
This includes the [lowered tilt](../a14/low.md) and the [endpoint tilt](../a12/slit.md). Here the first three rational derivatives are bounded by $100\rho b$, $2000b$, $45000\rho$. Where $\Re w\ge.5$ use instead $200\rho b^2$, $800\rho b^2$, $4800\rho b^2$ by retaining the real part of $z$ in the denominator. The signs remain unchanged, so $|h'(s)|\le1.01b$ still, which suffices for the entire descent proof. The central derivative bound $16$ and lower bound $h(s)\ge-10^{-6}$ also persist. For upper curvature use the same $87b$ error when $s\ge.5$, and for $0\le s\le.5$ use $2083b\le(2.5-T^2)v$. For $s<0$, $1+(176+2006+38\cdot2.02)b<2.5v$. The third derivative estimate up to height $.001$ holds since $88+300p+24b+45000\rho<400$.

Finally if $v\le.0001$ then $|F_x'''(s+iy)|\le4$ for $|y|\le.0002$ at all the indicated parameter choices. Indeed $p-x\le v^2+2.02b$, and by the [localized kernel calculation](../lead/exponent/finite.md#kernel-and-error-estimates),
$$
 |F_x'''|\le2T^2/3+300(v^2+2.02b)+4000\cdot.00023+24b+4800\rho b^2<4.
$$

An [optional change of $U$](optimal.md) reaches the maximal slope for the prescribed slit data with the same estimates.
