# Finite low slit from $m=10^{12}$ and $m b^2\ge4.45$

Use the statement and notation of [the low slit theorem](../lead/exponent/low.md), retaining both choices of bank, $2\le Y_0\le2.25$, $c\ge.30$ and the same packet hypothesis at the new $q_0$. Replace the size and loss conditions by
$$
 m\ge10^{12},\quad \tau=mb^2\ge4.45,\qquad
 \eta=3.65\rho+112b+\frac{3.35+\frac12\log\tau}{\tau},\qquad
 q_0=p(1-(1-\eta)b).
$$
Then the **same Gaussian and density conclusions hold**. In the full height range $m\ge3\cdot10^{12}$ automatically gives $\tau\ge4.45$. For both [product-packet heights](product.md), already $m\ge10^{12}$ suffices. At the elementary bank $Y_0=2.2068$, $c=.3133$ or the harmonic bank $Y_0=2.2238$, $c=.31406243$, the condition $m\ge2\cdot10^{12}$ suffices.

This proof uses the [lowered polynomial threshold](envelope.md). The [directed checks](crossing.py) cover the changes from the [audited proof](README.md), whose equation numbers are retained. Write $T=\pi/2$, $p=2/\pi$. Keep $d=2b$, $z=w+d$ and use
$$
 h=U-1.25\rho b z-4.44b^2\frac{z}{1.85\rho+z},\qquad
 W(w)=e^{w^2}\frac{b^2}{(w+3b)^2}.
$$
The [descent and curvature estimates](../a41/slit.md#other-rational-terms) apply. The three rational derivative bounds remain $3\rho b,4b,7\rho$. The exact first bound $2.4\rho b$ will help at the minimum. We still have $1.36\cdot10^{-6}<b<7\cdot10^{-6}$, $\rho<.00265$, $q_0>.6366$, and now $0<\eta<.94$ by monotonicity of the last loss term.

## Minimum and displaced edge

By $U'(s)\le b$ and $D'(-1.01b)\le-1.01b+44(1.01b)^2$, we have $F'(-1.01b)<0$. Also $F'(-.98b)/b\ge.02-50b-3.65\rho>0$. Hence $-1.01b<s_0<-.98b$. For $s_0\le s\le0$, integrate $U'\le b$ from the right, and use $z\ge0$. This gives
$$
 F(s)\ge s^2/2+b s-3.65\rho b(s+2b)-(88/6)(1.01b)^3,
 \qquad F(s_0)\ge(-.5-3.65\rho-22b)b^2. \tag{2}
$$

On the left edge put $t=y^2/b$, $R(t)=4.44 t/(1.85^2+t)$. We claim $|H/W|\le e^{mC}$ for
$$
 C=(-.5-\eta+90b)b^2.
$$
For $|y|\ge.01$ use $R(t)>3.581$ and $J_d\le(2+20000b)b^2$. For $|y|\le.01$ we have
$$
 \Re U(-d+iy)\le (-2+24(d^2+y^2))b^2,
$$
by $|U'''|\le24b$ and oddness at zero. Thus $J_d+\Re U\le.01b^2$ by $J_d\le(2+414b)b^2$. This suffices for $t\ge1.8$ by $R(1.8)>1.5$.

For $t\le1.8$ we improve $J_d$ by estimating third derivatives about $1$. On the rectangle the distance to $1$ is less than $.00356$. Cauchy's estimates on radius $.4$ give $|D^{(4)}|\le657$, $|Z^{(4)}|\le2813$. Since $D'''(1)=\pi^2/3$, $Z'''(1)=2T^3$ by the series of the sine and tangent, we obtain $|D'''|<6$, $|Z'''|<18$, $|Z''|<2.65$. Together with $|Z'|<2$ and $a_v>1.5$ for horizontal displacement $0\le v\le d$, these give
$$
 |\partial_v^3 J_v|\le6+18/1.5+6\cdot2.65/1.5^2+2(2/1.5)^3<31.
$$
Hence $J_d\le(2+42b)b^2$ and $\Re U\le(-2+44b)b^2$. The [audited vertical estimate](README.md#displaced-edge-and-real-minimum) is unchanged because $1.8<1.7^2$. Thus
$$
 q_0 a_d(y)\ge 1+(1+\eta-2b)b-.84y^2.
$$
Use the tangent to $I_+$ at $1+b$. Its slope is independent of $\eta$, permitting the larger losses here. Specifically
$$
 I_+(q_0 a_d)\ge\frac{(.5+\eta-2b)b^2-.84by^2}{1+b}
 \ge(.5+\eta-4b)b^2-.84by^2 .
$$
Since $R(t)\ge .84t$ for $0\le t\le1.8$, the claim follows from $42+44+4=90$.

## Other boundaries

Keep $x_*=X(1-.6\rho)$. As before $0<p-x_*<.87b$. In the excess integral over $[x_*,p]$ use $1/x<1.58$ and $1-\sigma_x\le\sqrt{2(p-x)}$. The second bound follows from $p-P(1-v)\ge.5v^2$ on $[0,.01]$ since $.87b<.5(.01)^2$. The excess is at most
$$
 (2\sqrt2/3)1.58(.87b)^{3/2}<1.21b^{3/2}.
$$
The right edge penalty is $1.25b^{3/2}$, so the high energies and subtracted term cost at most $(m^2+3)e^{-.04m b^{3/2}}$. The banks have penalty $.625b^{3/2}$. These five integrated costs together are below $.001b e^{mC}$ by
$$
 6m^2 e^{-m(.04-1.44\rho)b^{3/2}}<.001 b.
$$
Indeed $m b^{3/2}=m^{1/4}\tau^{3/4}$. Replace $\rho$ in the parenthesis by $.00265$ and $\tau$ by $4.45$. This gives an upper bound decreasing in $m$ from the checked initial point, using $b>1.36\cdot10^{-6}$ on the right. The left integral costs at most $.501b e^{mC}$.

## Strengthened local drop and kernel

In the notation of the low slit proof, $v=1-s\ge .6\rho>.000699$. We use
$$
 F_x(s)-\Re F_x(s+iy)\ge .3v y^2\qquad (|y|\le.01).
$$
For $s\ge0$ the unperturbed drop is at least $.31v y^2$ by [the local gamma bound](../a43/gamma.md#a-uniform-local-drop). For $s<0$ its derivative is at least $y/(1+y^2)-164d y$ at positive heights in this range. The perturbation costs at most $327bv y^2$ by [the bank estimate](../a41/slit.md#tilt-estimates-and-assembly).

For $|y|\le.001$ use the uniform third derivative bound
$$
 |F_x'''(s+iy)|\le J:=1.7+300v^2+2500\sqrt{v^2+10^{-6}} .
$$
Indeed $p-x\le v^2+2.02b$ by [the sine integral bound](../a15/saddle.md#strip-bounds) on $s\ge0$, with the case $s<0$ immediate. The fourth derivative of $D-xZ$ costs at most $42/.4^3+72p/.4^4<2500$ by Cauchy. Now use $(D-xZ)'''(1)=-2T^2/3+(p-x)Z'''(1)$ and $|h'''|\le24b+7\rho$.

We have $.3\le a=F_x''(s)/(2v)\le1.25$. For $\ell=(mv)^{-1/2}$ the comparison with the same Gaussian and rational factor as in [the original proof](../lead/exponent/low.md#the-low-energy-integral) now costs
$$
 7\ell+6\ell^2+\frac{J}{.54\sqrt{mv^3}} <.365 .
$$
This follows by integrating the same errors with $e^{-.3u^2}$. To check the upper bound use $\sqrt v<1.01$ and
$$
 mv\ge.6 m^{3/4}\tau^{1/4},\qquad
 mv^3\ge.6^3 m^{1/4}\tau^{3/4},\qquad
 \sqrt{\frac{v^2+10^{-6}}{mv^3}}=\sqrt{\frac1{mv}+\frac{10^{-6}}{mv^3}} .
$$
The central heights $.001\le |y|\le1.9$ retain drop $5\cdot10^{-8}v$ by splitting at $.01$. These verticals and the omitted Gaussian tail after division cost at most
$$
 4r e^{-5\cdot10^{-8}r^2}+\frac{10}{.001r}e^{-3\cdot10^{-7}r^2},\qquad r=\sqrt{mv}.
$$
Including the divided connectors and outer tails, bounded by $100\sqrt m\,b^{-2} e^{-.2m}$, these errors sum to less than $.001$.

The retained Gaussian fraction is at least $1-5\ell^2/(s+3b)^2$ by the second moment. For $s>.001$ it exceeds $.994$ since the denominator is greater than $.001^2$. For $s\le.001$ use $v\ge.999$ and $s+3b>1.99b$ to obtain at least $1-5/(.999\cdot1.99^2\tau)>.71$. In this case $a<.55$, since $D''(s)\le1+88(.001)$, $|h''|\le10b$ and $-x Z''(s)\le38\cdot2.02 b$ by convexity of $Z$ on $[0,1]$ and $0\le x\le2.02 b$ when $s<0$. Restoring the normalization gives
$$
 K(x)\ge .19\ell W(s)e^{m F_x(s)} \tag{3}
$$
since both $.994\sqrt{\pi/1.25}-.366$ and $.71\sqrt{\pi/.55}-.366$ exceed $.19\cdot2\pi$. The contour therefore yields
$$
 \int_{[0,x_*]}\ell W(s)e^{m F_x(s)}\,d\nu(x)\le2.65 b e^{mC}. \tag{4}
$$

## Reconstruction at the smaller values of $\tau$

For $s\in[-2b,.001]$ we have $F''\ge 1-88(.001)-10b>.9$. Hence for $r=(s-s_0)/b$ the ratio $e^{m(F(s_0)-F(s))}/W(s)$ is at most
$$
 (2.02+r)^2e^{-.45\tau r^2}\le 2.02^2\exp(1/(.45\tau\cdot 2.02^2))<4.62.
$$
For $s\ge .001$, use $F(s)\ge F(.001)$ and $4b^{-2}e^{-.45\cdot10^{-6}m}<1$. This gives (5) with $4.62$.

Use the same pole contour and the same $\delta=.5/\sqrt m$ as in [the audited reconstruction](README.md#reconstruction-and-conclusion). Here $\delta<.238 b$, so the shifted lines stay in the strip and $|W(s'+iy)|\le1.30W(s)e^{-y^2}$ since $s+3b>1.99b$. A displacement still implies $v>.24$. Through height 1 use $|F_x'''|\le88+300p+500b+7\rho<280$, giving horizontal loss $140\delta y^2+31\delta^2$. For $|y|\le.001$ the coefficient of $\delta^2$ drops to $1.5$ as before, so the drop after displacement is at least $.299v y^2-1.5\delta^2$.

Keep the dependence of the pole factor on height. With $t=y/\ell$, its cost is at most $2\sqrt m(1+4t^2/v)^{-1/2}$, bounded by $2\sqrt{m(1+2b)}(1+4t^2)^{-1/2}$. Write $L=\sqrt{\pi/.299}$. Then
$$
 \int_{\mathbb R}\frac{e^{-.299t^2}\,dt}{\sqrt{1+4t^2}}
 \le \int_{-L/2}^{L/2}\frac{dt}{\sqrt{1+4t^2}}=\operatorname{arsinh} L.
$$
Indeed the Gaussian and the indicator have equal mass, and the difference of the two weights has the right sign inside and outside the interval after subtracting the endpoint value from the common reciprocal square root. Thus the small-height cost is at most
$$
 \frac{1.30 e^{.375}}{\pi}\sqrt{1+2b}\operatorname{arsinh} L<1.14
$$
in (6).

From $.001$ to $.01$ use $140\delta+31\delta^2\cdot10^6<.001\cdot.24$ to retain $.299v y^2$. From $.01$ to 1 use $140\delta+31\delta^2\cdot10^4<.0003\cdot.24$ to retain $.0002v y^2$. From 1 to 1.9 use $16\delta<.0003\cdot.24$ to retain $.0002v$. When undisplaced use the original drops. These three ranges together cost a coefficient at most $4\sqrt{mv}e^{-2\cdot10^{-8}mv}<.004$. The connectors and tails are still negligible by the same estimate as in (3) and the pole bound $2\sqrt m$. This proves (6) with $1.15$ in place of $3.2$.

Combining the boundary, shifted and residue costs as before gives
$$
 R(1/Z(u))\le 28\sqrt\tau e^{m(C-F(s_0))}\le28e^{-3.35}<.99
$$
since $4.62(.502/\sqrt{4.45}+2.65(1.15+1.01))<28$. The gap and small-$t$ arguments still apply since $\eta>2b$ and $.81^m+.99<1$. This proves the asserted conditional conclusions.
