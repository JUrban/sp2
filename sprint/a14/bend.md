# A detour at the end of the slit

The [fixed-slit derivative bound](optimal.md) can be exceeded using a packet estimate that holds also at moduli greater than one. This note gives a construction and directed [checks](bend.py) with [output](bend.log). Assume the [three-row packet theorem](../a26/three.md) at $D_{\rm pkt}\ge3.87318$ and the [localized contour theorem](../lead/exponent/finite.md), with the [sharper gamma conversion](../a32/improvements.md#finite-operator-and-density-bounds). Then for unrestricted sphere packings
$$
 -\frac{\log_2\Delta_n}n\ \ge\ \frac12\log_2(2\pi/e)+
 \begin{cases}
 2.6059\cdot10^{-11},& n\ge2\cdot10^{24},\\
 2.6209\cdot10^{-11},& n\ge10^{27}.
 \end{cases}
$$
The second bound improves the first whenever applicable. Using the original localized conversion instead yields $2.5790\cdot10^{-11}$ and $2.6198\cdot10^{-11}$ respectively.

## The modified tilt

Use the notation of the [slit proof](slit.md) and put
$$
 Y_0=3.93656,\quad t=e^{-\pi Y_0},\quad A=\cosh(\pi Y_0),\quad c=.318242,\qquad
 B=.0565,\quad \delta=.0015 .
$$
Here $t<.0000043$, $117000<A<118000$ and $A/c<370000$. Define
$$
 j=\frac{\sin(\pi w)/A}{1+\sqrt{1-(\sin(\pi w)/A)^2}},\quad
 \zeta=e^{i\pi(w-1/2)}/t,\quad
 a=\zeta\sqrt{1-\zeta^{-2}},\qquad K(w)=\frac1{a+iB},
$$
using principal square roots. The upper slit is $0<\zeta\le1$. On $0<\Re w<1$ away from this slit, $a$ is in the right half-plane. Indeed $\Re\zeta>0$ and $a^2=\zeta^2-1$ avoids the nonpositive reals, and for $\zeta>1$ one has $a>0$. Conversely $\zeta=\sqrt{1+a^2}$ gives the inverse on the right half-plane. The upper left bank maps to $a=-iV$ for $0\le V<1$.

On this bank cut out the triangle
$$
 a=X-iV,\qquad 0\le V\le.125,\qquad
 0\le X\le X(V):=\min(.98V,1.3(.125-V)).
$$
The boundary in the interior is now the curve $X=X(V)$. On the lower slit make the conjugate change in $w$. Put
$$
 U(w)=\frac cA\big(j+\delta[K(w)+\overline{K(\bar w)}]\big),\quad
 b=U'(0)=\frac{\pi c}{2A^2}+\frac{2\delta c}A\frac{\pi t}{L(L-Bt)^2},\qquad L=\sqrt{1+t^2}.
$$
The detours remove both poles. The triangle has distance at least $.039$ from $-iB$ on each sloping side, and its base contains $-iB$. Thus $|K|\le1/.039$ on the retained domain in the strip $0\le\Re w\le1$. On $-2b\le\Re w<0$ the real part of $a$ is negative by the same sign argument, and $|\Im a|\ge .99$ since $\Re \zeta^2\le0$. Both verticals $\Re w=0,1$ have $\Re a=0$. Hence $|U|<6\cdot10^{-6}$ everywhere, $\Re U=0$ on these verticals and $\Re U\le0$ to their left on $[-2b,0]$. The function $U$ is real on the real segment and odd near zero by reflection, so $U(0)=U''(0)=0$.

## Packet margin near the tip

Write the upper detour as $w=.5-u+iY$ and put $W=.5+u+iY=1-\bar w$. On it
$$
 Y_0\le Y=Y_0-\pi^{-1}\log|\zeta|<3.94,\qquad
 0\le u=\frac1{2\pi}\arctan\frac{2XV}{1+X^2-V^2}\le.324 X V<.006.
$$
Indeed $|\zeta|^4=1-2(V^2-X^2)+(X^2+V^2)^2\le1$ by $X\le.98V$ and $V\le.125$, and $|\zeta|^2\ge1-V^2$. We use $z=Z(W)$, $\rho=|z|$ and claim that on this rectangle of $u,Y$
$$
 1\le\rho\le\frac{\Im z}{\Re z},\qquad
 \frac{\Im z}{\Re z}\ge3.87318,\qquad
 \frac12\log(2(\rho-\Im z))-\Re D(W)
 \ \ge\ L_0(Y)-.035u^2, \tag{1}
$$
where $L_0(Y)=\log|Z(.5+iY)-i|-\Re D(.5+iY)$.

To verify these inequalities put $r=e^{i\pi W}$ and $r_0=.0000043$. We have
$$
 z=i\frac W{W-1}\frac{1+r}{1-r},\quad
 z-i=i\frac{1+(2W-1)r}{(W-1)(1-r)},\quad
 (D(W)+\log(W-1))'=\frac{2i\pi W r}{1-r^2}.
$$
The logarithmic derivative of $\rho$ in $u$ lies strictly between 0 and $.0647$, since that of $|W/(W-1)|$ lies in $[1/16,1/Y^2]$ and the remainder costs at most $2\pi r_0/(1-r_0^2)$. Thus $\rho-1\le .065u$ and $|z-i|>.249$ by the formulas. The argument of $z$ equals
$$
 \frac\pi2-\arctan\frac{Y}{Y^2-.25+u^2}+\arg\frac{1+r}{1-r}.
$$
It lies between 0 and $\pi/2$. The first two terms increase by at least $.015u^2$ from zero displacement, by differentiating in $u^2$. The final term is even and its second derivative is bounded in absolute value by $J=2\pi^2r_0(1+r_0^2)/(1-r_0^2)^2<.0001$. Thus the minimum of the ratio occurs at $u=0$. The [midline formula](slit.md#the-unit-circle) gives the desired bound there since $x=(Y+e^{-\pi Y}/2)/(1-2Ye^{-\pi Y})$ is increasing for $Y\ge Y_0$ and $x-1/(4x)>3.87318$ at $Y_0$.

The difference $E=\log|z-i|-\Re D(W)$ is even in $u$ by reflection, as $Z(1-\bar W)=1/\bar z$ and $\Re D(1-\bar W)=\Re D(W)-\log\rho$. By the displayed formulas its second derivative is bounded in absolute value by
$$
 \frac{(8\pi^2+4\pi)r_0}{1-8r_0}
 +\left(\frac{(8\pi+2)r_0}{1-8r_0}\right)^2
 +\frac{\pi^2r_0}{(1-r_0)^2}
 +\frac{2\pi r_0}{1-r_0^2}+4J <.001 .
$$
Here $|W|<4$ and $|2W-1|<8$. Since $2(\rho-\Im z)=|z-i|^2-(\rho-1)^2$, the logarithmic loss from $E$ is at most $.5(.065/.249)^2u^2/(1-(.065\cdot.006/.249)^2)$. This proves (1).

## The detour inequality

The [fixed-slit estimate](optimal.md#comparing-the-elementary-coefficient) gives
$$
 L_0(Y)\ge \frac{c+2\cdot10^{-7}}{\cosh(\pi Y)}
 \qquad(Y\ge Y_0).
$$
On the retained straight banks $\Re K=0$ at the upper slit and $|K(\bar w)|\le 2t^2|\zeta|$ since $|\zeta(\bar w)|=1/(t^2|\zeta|)$. Also $A/\cosh(\pi Y)=|\zeta|(1+t^2)/(1+t^2|\zeta|^2)\ge|\zeta|$. Thus $\Re U\le L_0(Y)$ on these banks and their conjugates.

For the detour we need
$$
 \Re U(w)\le L_0(Y)-.035u^2. \tag{2}
$$
On the triangle one has
$$
 j=\frac{(1+t^2)\zeta-a\sqrt{1-t^4\zeta^2}}{1+t^2\zeta^2}.
$$
This follows by rationalization using $\sin(\pi w)/A=(1+t^2\zeta^2)/((1+t^2)\zeta)$, with the sign fixed by continuation from $\zeta>1$ near 1. Hence $|j-(\zeta-a)|\le5t^2$. On the detour $\Re K=X/(X^2+(V-B)^2)$, whereas the conjugate correction again has modulus at most $2t^2|\zeta|$. The [directed cover](bend.py) of the two straight segments in $a$ with $10000$ cells each gives
$$
 \frac{\delta}{X^2+(V-B)^2}+1400X V^2<.999 .
$$
Since $.035(A/c)(.324)^2<1400$ it follows that
$$
 (A/c)(\Re U+.035u^2)\le |\zeta|+6t^2 .
$$
The excess $6t^2$ fits in $(2\cdot10^{-7}/c)|\zeta|$ by $|\zeta|>.99$, proving (2).

## Derivative estimates and contour transfer

The modified tilt preserves all local estimates in [the endpoint proof](../a12/slit.md). In detail, for $|\Im w|\le1.1$, put $v=t e^{-i\pi w}$ and $S=\sqrt{1+v^2}$. Then
$$
 K=\frac{i v}{S-Bv},\qquad K'=\frac{\pi v}{S(S-Bv)^2}.
$$
This gives the derivative $b$ above. Since $|v|\le32t$, we have $|K'|\le1.001\pi |v|$. Together with the explicit derivative of $j$ in [the slit proof](slit.md#the-analytic-tilt), this implies $|U'|\le20b$ at these heights and $|U'|\le1.001b$ on the real segment. Thus $|U''|\le40b$ on the real segment by Cauchy's estimate with radius $.5$, and $|U'''|\le4000b$ up to height 1 using radius $.1$. These bounds apply equally on disks slightly extending across the vertical edges. For $s\ge.5$ on the real segment $U'(s)\le0$. Indeed,
$$
 \Re K'(s)/(\pi t)=\cos(\pi s)+2Bt\cos(2\pi s)+E,\qquad |E|\le 20t^2
$$
by $|S-1|\le t^2$ and the series for $(1+u)^{-2}$. On $[.5,.6]$ the second cosine is below $-.8$, and on $[.6,1]$ the first is below $-.3$. The $j$ derivative is nonpositive as before. In particular $U'(s)\le-.9b$ when $1-s\le.0001$, already by the $j$ part.

Use the [joint normalization](../a15/slit.md#normalization-and-packets) and either finite conversion in the statement. In both cases $\sqrt b<.0000061$, $m b^2>1312$, $m b^{3/2}>2\cdot10^8$, and $q_0\ge (2/\pi)(1-b)>.6366197$. Put $h=U-\lambda b(w+2b)$ plus the same rational penalty as in that conversion. The derivative estimates imply $|h'|\le1.01b$ on the real interval. The short-height descent, real saddle, and left edge estimates use exactly the derivative bounds above, the left sign, and the vanishing real parts on $\Re w=0,1$. For the long heights only the bound $|U|<6\cdot10^{-6}$ is needed. The low-energy contour deformations remain below height $3.5$ in absolute value, and the right edge is unchanged in real part.

On an upper detour (1) ensures the packet estimate at $z=Z(W)$, with $2(\rho-\Im z)<1$ by the explicit formula for $z-i$. Subtracting the diagonal thus gives
$$
 [2(\rho-\Im z)]^{m/2}|f(Z(1-w))|\le4
$$
by conjugation. Using $\Re D(1-w)=\Re D(W)$, (1) and (2) give $|H/\mathcal W|\le4 e^{-.494m\lambda b}$ there, with $\mathcal W$ denoting the finite contour window. The same holds by conjugation on the lower detour, and the old bounds hold on the retained banks. As $\lambda\ge3\sqrt b$, all these bounds retain an exponent at most $-m b^{3/2}$. Each new detour has length below $.1$ because $|dw/da|=|a|/(\pi|1+a^2|)<.06$ and the triangular path has length below $.4$. Along the detours $|\mathcal W|\le1$ and the reconstruction pole is at distance greater than 1. Thus the new pieces fit in the original $.01b$ relative error allowance, for example by increasing $6m^2$ to $10m^2$ in $6m^2 e^{-m(b^{3/2}-b^2)}<.01b$. All endpoints admit the same limiting contour by boundedness.

This proves applicability of both conversions. The [directed checks](bend.py) evaluate the resulting $(1-\eta)b/(2\log 2)$ at $m=10^{24}$ and $m=5\cdot10^{26}$, with $\eta$ decreasing thereafter. In particular $3.6336202\cdot10^{-11}<b<3.6336203\cdot10^{-11}$. The finite Gaussian operator conclusions of the respective conversions hold with this $b$ as well.
