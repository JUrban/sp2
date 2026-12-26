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
| 2.4 | .31511025 | 2.30251 |
| 2.4949 | .31575254 | 2.400018 |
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

