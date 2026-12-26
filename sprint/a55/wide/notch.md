# Local displacement gives strict gain from dimension $7.8\cdot10^9$

For unrestricted congruent ball packings in $\mathbb R^n$ put $\beta=\frac12\log_2(2\pi/e)$. The following lower bounds on $-\log_2(\Delta_n)/n-\beta$ hold in units of $10^{-6}$ from the given dimension onward.

| Packet | Minimum $n$ | $L$ | $\gamma$ | Gain |
|---|---:|---:|---:|---:|
| Two extra caps | $7.8\cdot10^9$ | 1.53 | .014 | .024934 |
| Two extra caps | $8\cdot10^9$ | 1.52 | .030 | .053430 |
| Two extra caps | $10^{10}$ | 1.45 | .110 | .195912 |
| Classical only | $9\cdot10^9$ | 1.53 | .014 | .022898 |
| Classical only | $10^{10}$ | 1.48 | .080 | .130848 |

The key is to displace only a short segment of the left edge, by a distance comparable to $\sqrt b$. An explicit analytic correction cancels the leading cubic on the displaced portion and gives a favorable real part on the rest. The resulting exponential rate is proportional to $b^{3/2}$. The Cauchy reconstruction also uses the sign of the central pole integral.

## Inputs and notation

Use $n=2m$, $p=2/\pi$, $T=1/p$, $\chi=T^2/3$, and the [a52 normalization and detours](../../a52/lower/README.md#normalization-and-contours). In order of the two packets take
$$
 (Y_0,c,D_0)=(2.17363,.3129091,2.070),\qquad(2.18727,.3130743,2.084)
$$
respectively and put
$$
 b=1.072076\frac{\pi c}{2\cosh^2(\pi Y_0)},\quad
 \rho=\sqrt b,\quad q_0=p(1-\gamma b).
$$
Here $2.26742\cdot10^{-6}<b<2.46902\cdot10^{-6}$. The [two-sided packet](reduced.md) and [dual envelope](envelope.md) both hold for $m\ge 2\cdot10^9$. Keep the geometry and four-pair $U$ of [the spectral proof](../../lead/spectral/README.md). In particular $U'(0)=b$. We use the audited [bounds on $U$](README.md) throughout $0\le\Re w\le1$ on the retained domain, and as far left as $-1.01 b$ for auxiliary saddle lines. The only wider extension will have $|w|<.01$, where all functions $U,Z,D$ are regular by their formulas and $\Re Z>0$ by $Z(0)=p$, $|Z'|\le8$.

Normalize a nonsingleton finite family and its nonnegative maximizing weights as in a52. Thus $f$ is the off-diagonal form, $R(t)=t^mf(t)$ has positive maximum one, and
$$
 G(t)=t^{-m}(1+f(1/t))=\int_{[0,\infty)}e^{-mtx}\,d\nu(x)
$$
for a positive measure with finite Laplace transform. Assume the normalized squared scaled gap $q\ge q_0>.6366$. The real operator bound holds with $M=1$. The real gap bound gives $R(t)\le e^{-mI_+(q_0t)}$ where $I(z)=z-1-\log z$ and $I_+(z)$ equals $I(z)$ above one and vanishes elsewhere.

## Correction and contour

Use $1.42<L<1.54$, $\epsilon=.002$, $\lambda=.017$, $r=1/2$, and
$$
 k=\chi L^2/2<1-\lambda-\gamma,\qquad C=kL/3 .
$$
For the principal square root introduce
$$
 S(z)=\sqrt{L^2+z^2},\quad u(z)=\frac{L}{S(z)+z},\quad
 V(z)=C\left(\frac{3u(z)+u(z)^3}{4}-1\right).
$$
In the plane cut from $\pm iL$ out along the imaginary axis,
$$
 V(z)=\frac\chi6\left(S(z)^3-z^3-\frac32 L^2z-L^3\right),\quad
 V(-z)=V(z)+kz+\chi z^3/3. \tag{1}
$$
This follows by $u=(S-z)/L$. The derivatives are
$$
 V'=-(k/2)u^2,\qquad V''=ku^2/S,\qquad V'''=-ku^2(2+z/S)/S^2.
$$
For $\Re z\ge0$, $\Re S(z)\ge\Re z$ by squaring the formula for the real part of a square root. Also $|u|\le1$ by $1/u-u=2z/L$ and $\Re u\ge0$, with boundary cases by continuity. Hence $\Re V\le0$. For $\Im z\ge0$ on this half-plane, $\Im S\ge0$, $\Im u\le0$. Thus $\partial_y\Re V(x+iy)=(k/2)\Im u^2\le0$.

Set
$$
 z=w/\rho+\epsilon,\qquad h(w)=U(w)-\lambda bw+\rho^3 V(z),
 \qquad W(w)=e^{w^2}\left(\frac{1+r}{r+S(z)/L}\right)^2.
$$
Write $F=D+h$, $F_x=F-xZ$, $X=F'/Z'$, where $Z,D,P$ have [the usual definitions](../../a15/README.md#notation). Use the holomorphic identity
$$
 H(w)=W(w)e^{m(D(1-w)+h(w))}f(Z(1-w))
 =W(w)\left(e^{mF(w)}G(Z(w))-e^{m(D(1-w)+h(w))}\right).
$$

On the imaginary axis replace the segment $|\Im w|\le t_0\rho$, $t_0=L-.01$, by its translate to $\Re w=-3\rho$ and the two horizontal connectors. There $|w|<3.4\rho$. Both cuts of $S(z)$ are outside the contour, and $r+S(z)/L$ has positive real part. Retain the right edge, four detours and retained banks unchanged. The bounds at infinity in [the slit argument](../../a14/slit.md#contour-integrals-and-reconstruction) still apply since $\Re V\le0$ on the original strip and $|W|\le9e^{1-y^2}$ there. Use $dw/(2\pi i)$ with upward orientation on vertical integrals. Absolute contour costs include $|dw|/(2\pi)$.

## Descent on the saddle lines

All saddle lines and their horizontal shifts below have $s=\Re w\ge-1.01b$, hence $\Re z\ge\epsilon-1.01\rho>0$. They may be used for individual low-energy integrals even where they extend left of the new contour. In the central rectangle these integrands are regular throughout this extension. At greater heights only the original right edge will be used in those integrals.

On the real segment $[-1.01b,1]$ one has $|h'|\le1.02b$, with $h'\le0$ on the right half. Indeed $U'$ has the sign of $\cos(\pi s)$ and modulus at most $b$, and $-k/2\le V'\le0$. On $s\ge1/2$ use $u(z)\le L/(2z)$, so $|V'|\le L^2b/2$ and $\rho|V''|\le2L^2b^2<b$. On the whole real segment $0\le\rho V''\le\rho/L$. In particular $F'(-1.01b)<0<F'(-.4b)$ from $D''(0)=1$, $|D'''|\le88$, $U'(0)=b$ and $|U''|\le6b$ there.

For $s$ on this segment put $x=X(s)$ and $v=1-s$. As in [a52's descent](../../a52/lower/README.md#descent-minimum-and-curvature), on the retained heights
$$
 F_x(s)-\Re F_x(s+iy)\ge
 v\begin{cases}
 .3y^2& |y|\le.01,\\
 .008y^2& .01\le |y|\le1,\\
 .0005& |y|\ge1 .
 \end{cases} \tag{2}
$$
Only the derivative errors change. The vertical contribution of $V$ is favorable. The perturbation loss up to height one is at most $328bvy^2$ by $250+2\cdot1.02\cdot19\cdot2<328$. Above one it is at most $.0012+b+2.04b\cdot6<.0013$. The [unperturbed bounds](../../a41/slit.md#unperturbed-estimates) and the [local drop](../../a43/gamma.md#a-uniform-local-drop) still apply. In particular for the negative segment use width $1.01b$ in those estimates. When $v\le.05$ the first coefficient improves to $.65$ since $\Re Z'(s+iy)\ge T-3.5v-150y^2$ and $\Im P\ge vy$ at positive heights through $.01$.

It follows that $X$ increases strictly and $X(1)\le p$. Let $s_0=X^{-1}(0)\in(-1.01b,-.4b)$, $F_0=F(s_0)$. Since $h(0)=\rho^3 V(\epsilon)\ge-.001\rho^3$ and $h'\le b$ on the negative segment,
$$
 F_0\ge .49s_0^2+bs_0-.001\rho^3\ge-.002\rho^3 . \tag{3}
$$
For $x=X(s)\ge0$ and $v\ge1.4\rho$ we have $F_x''(s)\le2.5v$. The error above $TP'(s)$ on $s\ge1/2$ is at most $(7+38\cdot2.04)b<87b$. On $0\le s\le1/2$ use $(6+38\cdot2.04)b+\rho/L<(2.5-T^2)/2$. Thus the same bounds on $P'$ as in a52 apply. For $s<0$ use $x\le2.04b$ and $D''(s)\le1+88\cdot1.01b$. More generally on $s\le.001$ with $x\ge0$,
$$
 F_x''(s)\le1+88\cdot.001+6b+\rho/L+38\cdot2.04 b<1.1v
$$
by $Z''(s)\ge0$ for $s\ge0$. For the connectors at heights $\pm1.9$ and the original outer tails retain the $.2$ margin of [a41](../../a41/slit.md#central-rectangle-and-tails) relative to any real point in $[-1.01 b,1]$ for all $0\le x\le p$. Indeed $h(s)\ge-1.01b^2-\lambda b-\rho^3>-10^{-6}$, and the upper bound on the real tilt at those heights is $.0012+1.01\lambda b^2$, which still gives the stated $-.60,-.77$ bounds.

## Cost of the left boundary

We bound the absolute contribution of each piece divided by $\rho e^{mF_0}$. On $w=iy$, $|y|\ge t_0\rho$, the unperturbed edge and $U$ have zero normalized log cost. Also
$$
 \Re V(it)=C((1-t^2/L^2)_+^{3/2}-1),
 \qquad
 \Re V(\epsilon+it)\le \Re V(it)+k\epsilon/2
$$
by (1) with boundary values from the right and by the derivative formula. Let
$$
 D_*=C(1-(1-t_0^2/L^2)^{3/2})-k\epsilon/2,\qquad h_*=\sqrt{1-r^2}.
$$
The contribution from both outer rays is bounded by
$$
 \frac{(1+r)^2}\pi\left(\frac{L-t_0}{r^2}
 +\frac L{2h_*}\log\frac{1+h_*}{1-h_*}\right)e^{-m\rho^3(D_*-.002)}. \tag{4}
$$
Indeed for $t=|y|/\rho\ge L$,
$|r+S(\epsilon+it)/L|^2\ge r^2+|1+(\epsilon+it)^2/L^2|\ge t^2/L^2-h_*^2$.

For the other three pieces write $w=-\rho\zeta$ with $\zeta=j+it$, $0\le j\le3$, $|t|\le t_0$. Let $A=\Re Z(1+\rho\zeta)$ and $J=\Re D(1+\rho\zeta)-\log A$. The gap estimate bounds the log modulus of $H/W$ divided by $m$ by
$$
 J-I_+(q_0 A)+\Re h(w).
$$
Replacing $I_+$ by $I$ here gives the elementary upper estimate
$$
 \Re[D(1+\rho\zeta)-p Z(1+\rho\zeta)] + 1+\log p
 +\gamma b(p A-1)+\Re h(w).
$$
The possible extra cost when $q_0A<1$ is $I(q_0A)$. By $Z(1+j\rho)\ge T(1+j\rho)$, $|Z''|\le2.85$ in this rectangle from [a52](../../a52/lower/README.md#enlarging-the-displaced-edge), and $\gamma<.12$, we have
$$
 1-q_0 A\le b f_* - j\rho(1-\gamma b),\qquad
 f_*=.12+p\cdot2.85\cdot1.54^2/2 .
$$
Thus the extra cost vanishes for $j>.005$ and is at most $b^2 f_*^2/(2(1-b f_*))<.0045\rho^3$ otherwise.

For $|v|<.01$, series division at 1 gives
$$
 D(1+v)-pZ(1+v)+1+\log p
 =-\chi v^3/3-\pi^4v^4/288-\pi^4v^5/225+E,
 \qquad |E|\le36|v|^6 .
$$
Indeed $D'(1+v)=\pi(1+v)/\sin(\pi v)-1/v$ and $Z(1+v)=(1+v)\tan(Tv)/v$. The tail coefficient is at most $(11/(6\cdot.8^5)+12p/.8^6)/(1-.01/.8)$ by $|D'|\le11,|Z|\le12$ on the radius $.8$ disk. The errors in $U(w)=bw+O(4b|w|^3)$ and $pA-1=j\rho+O(2.85p|w|^2/2)$ use the indicated numbers as absolute constants by Taylor and $|U'''|\le24b$. Together with $E$ they cost at most $.003\rho^3$ since $|\zeta|<3.4$.

Put $P_*(z)=kz+\chi z^3/3$. By $1-\lambda-\gamma>k$ and (1), the upper bound for the log modulus divided by $m\rho^3$ becomes
$$
 \begin{aligned}
 Q(j,t)={}&\Re\left[V(\zeta-\epsilon)+P_*(\zeta-\epsilon)-P_*(\zeta)
 -\frac{\pi^4\rho}{288}\zeta^4-\frac{\pi^4\rho^2}{225}\zeta^5\right]\\
 &+.003+.0045\,\mathbf1_{j\le.005} .
 \end{aligned} \tag{5}
$$
In particular the unshifted cubic cancels. Set
$$
 A_*(j,t)=\left|\frac{1+r}{r+S(\zeta-\epsilon)/L}\right|^2
 e^{m\rho^3(Q(j,t)+.002)} .
$$
Then the remaining contribution is at most
$$
 \frac{e^{9b}}\pi\left(\int_0^{t_0} A_*(3,t)\,dt+
 \int_0^3 A_*(j,t_0)\,dj\right). \tag{6}
$$
The [directed script](shape.py) divides each of the two intervals in (6) into 512 equal cells. It encloses the functions on each full closed cell with Arb complex intervals, taking the larger allowance whenever $j>.005$ is uncertified. Every cell satisfies $Q<-.2$ and the ray constant satisfies $D_*>.2$. For the exponential it uses the lower bound on $\rho$ outside $Q$ and both bounds within it. Hence (4) and (6), even multiplied by $\sqrt m$, decrease on the claimed ranges because $.198m\rho^3>1/2$.

## Other boundaries

Use $x_*=X(1-1.4\rho)$. By $Z'(1-v)\ge T-3.5v$ and $.5v^2\le p-P(1-v)\le.55v^2$ for $0\le v\le.01$,
$$
 0<p-x_*\le(.55\cdot1.4^2+1.02/(T-3.5\cdot1.4\rho))b<1.76 b.
$$
Thus the [dual excess](../../a52/lower/README.md#right-edge-and-banks) is at most $3.49\rho^3$. Since $\Re V\le0$, the [envelope](envelope.md) bounds the right-edge contribution of $x>x_*$ and the subtracted term to $H/W$ by $(m^2+3)e^{-mb(\lambda-3.49\rho)}$. The [two-sided packet](reduced.md) and four-pair detour proof retain $m^2e^{-.46\lambda mb}$ on the four arcs and four banks. In these regions $\Re w\ge.46$, so the window factor multiplying $e^{w^2}$ has modulus at most $(1+r)^2L^2 b/.46^2<.001$ and each absolute window integral is below one. Since $\lambda-3.49\rho>.46\lambda$, all these contributions divided by $\rho e^{mF_0}$ are at most
$$
 10m^2\rho^{-1}e^{-mb(.46\lambda-.002\rho)}\le10^{-6}\sqrt{m_0/m}, \tag{7}
$$
where $m_0$ is any table endpoint and $m\ge m_0$. This follows already at $3.9\cdot10^9$ by [kernel.py](kernel.py), and the exponential beats the $m^{5/2}$ factor thereafter. Denote the sum of (4), (6), (7) by $B$.

## Low-energy kernel

For $0\le x\le x_*$ take $s=X^{-1}(x)$, $v=1-s\ge1.4\rho>.0021$, $\ell=1/\sqrt{mv}$ and $a=F_x''(s)/(2v)\in[.3,1.25]$. We prove
$$
 K(x)=\int_{\Re w=1} W(w)e^{m F_x(w)}\frac{dw}{2\pi i}
 \ge B_s\ell W(s)e^{mF_x(s)},\qquad
 B_s=\begin{cases}.365&s\le.001,\\ .12&s>.001.\end{cases} \tag{8}
$$

Move the central vertical at heights $[-1.9,1.9]$ to $s$. For $|y|\le.001$ put
$$
 J=\begin{cases}
 1.67+300v^2+300\sqrt{v^2+10^{-6}}&v\le.05,\\
 282&v>.05 .
 \end{cases}
$$
Then $|F_x'''(s+iy)|\le J$. In fact $|\Im z|\le Y=.001/\rho$, $2Y^2<L^2$ so $|z/S(z)|\le1$ and $|V'''|\le3/(L^2-Y^2)$. This gives the global bound by $88+300p+24b+3/(L^2-Y^2)<282$. Near 1, use $|V'''|<.001$ by $|u(z)|\le L/(2\Re z)$ and $|S(z)|\ge\Re z$. Use also
$$
 (D-xZ)'''(1)=-2\chi+(p-x)Z'''(1),\qquad
 p-x\le v^2+2.04 b.
$$
On the radius $.051$ disk about 1 the fourth derivative of $D-xZ$ has bound $7\pi^4/60+16pT^5/5+.051(264/.74^4+1440p/.74^5)<300$ by the same Cauchy estimate.

The ratio $|W(s+iy)|/W(s)$ is at most $9$ everywhere using $\Re S(z)\ge\Re z$ and $S(\Re z)\le L+\Re z$. For $s\ge.5$ use $(1+2L^2 b)^2<1.01$ from $S(\Re z)-\Re z\le L^2/(2\Re z)$. For $|y|\le.001$ and arbitrary $s$ the ratio is below $1.19$, since with $X_0=S(\Re z)/L\ge1$ it is at most
$$
 \left(\frac{r+X_0}{r+\sqrt{X_0^2-Y^2/L^2}}\right)^2
 \le\left(\frac{r+1}{r+.88}\right)^2
$$
by monotonicity in $X_0$. The logarithmic derivative is $2w-2z/(\rho S(z)(rL+S(z)))$. This yields
$$
 |W(s+iy)/W(s)-1|\le U_s|y|,\qquad
 U_s=\begin{cases}1.5/\rho&s<.5,\\7&s\ge.5.\end{cases}
$$

Normalize the central integrand with $y=\ell t$ by
$$
 Q_s(t)=\frac{W(s+i\ell t)}{W(s)}e^{m(F_x(s+i\ell t)-F_x(s))}.
$$
Let $g=.65$ for $v\le.05$ and $.3$ otherwise. Taylor with (2) gives on $|y|\le.001$
$$
 |Q_s(t)-e^{-at^2}|\le (U_s\ell |t|+Jm\ell^3|t|^3/6)e^{-gt^2}.
$$
For the remaining exact integral in the $t$ scale and the Gaussian tails use $R_0=1/\ell$ and $M=1.01$ if $v\le.05$, $M=9$ otherwise. A combined upper bound, including connectors and the original outer tails, is
$$
 T_s=\frac{(M+1)e^{-g10^{-6}R_0^2}}{g\cdot.001 R_0}
 +\frac{M e^{-.008\cdot10^{-4}R_0^2}}{.008\cdot.01 R_0}+2\cdot10^{-6}.
$$
The first two terms integrate (2) up to $.01$ and then 1. From 1 to 1.9 use $18R_0 e^{-.0005R_0^2}<10^{-6}$. For connectors and outer tails use $1000\sqrt m\,b^{-1}e^{-.2m}<10^{-6}$ by $W(s)\ge b$ and $|W|\le9 e^{1-y^2}$. These bounds decrease as $R_0,m$ increase.

The normalized absolute error integrated in $dt$ is at most
$$
 U_s\ell/g+J/(6g^2\sqrt{mv^3})+T_s<.80
$$
and below $.07$ if $s\le.001$. The [arithmetic](kernel.py) uses the lower bounds $.999,.5,.05,.0021$ in the four ranges of $v$. In the last range replace $300\sqrt v/\sqrt m$ by $300/\sqrt m$ so every term decreases. Therefore (8) follows by reality, $\sqrt{\pi/1.25}-.80>2\pi\cdot.12$ and $\sqrt{\pi/.55}-.07>2\pi\cdot.365$, using $a<.55$ for small $s$. By compact energy mass and Gaussian decay, the original right-edge orders of integration interchange absolutely. Applying the full contour identity for $H$ now yields
$$
 \int_{[0,x_*]} B_s\ell W(s)e^{mF_x(s)}\,d\nu(x)
 \le \rho B e^{mF_0}. \tag{9}
$$

## Signed pole comparison

For $-1.01b\le s\le1$ put $E(s)=e^{m(F_0-F(s))}/W(s)$. Then $E(s)\le1.001$, with $E(s)\le.001$ for $s\ge.0005$. Indeed $F''\ge1-88\cdot.001-6b>.9$ through $.001$ by $V''\ge0$ on the positive real axis. On this interval
$$
 \log(1/W(s))\le (s/\rho+\epsilon)^2/L^2
 \le 2(s-s_0)^2/(bL^2)+2\epsilon^2/L^2
$$
by $0\le s_0/\rho+\epsilon\le\epsilon$. This proves the first bound there. For $s\ge.0005$ use $F(s)\ge F(.0005)$ and $W(s)\ge b$.

Apply Cauchy's formula for $H$ at $u_0\in[-b,3/4]$ with pole $(w-u_0)^{-1}$. On all paid boundaries the pole modulus is below $1/(1.4\rho)$ by $t_0>1.4$. For each low energy on the right shift as in (8). Suppose first $s\ne u_0$ and set $d_0=(s-u_0)/\ell$. After dividing the shifted integral by $W(s)e^{mF_x(s)}$ the Gaussian comparison has real part
$$
 \frac1{2\pi}\int_{\mathbb R} e^{-at^2}\frac{d_0}{d_0^2+t^2}\,dt .
$$
It is nonpositive when $s<u_0$, and at most $1/2$ otherwise. The difference from this model in real part is at most
$$
 \frac1{2\pi}\left(\sqrt{\pi/g}\big(U_s\ell+J/(12g\sqrt{mv^3})\big)+T_s\right)<.2,
$$
and below $.012$ for $s\le.001$. Indeed divide the Taylor error by $|d_0+it|\ge|t|$. Its vanishing at zero makes the majorant integrable uniformly in $d_0$. On the remaining heights $|t|\ge.001/\ell>1$, and the connectors and outer tails obey $\ell/|w-u_0|\le1$ as well.

Only $s<u_0$ gives a residue. After division by $W(u_0)e^{mF(u_0)}$, its value $e^{-mx Z(u_0)}$ is at most $e^{m(F_x(s)-F(s))}$. Compare the shifted integral and possible residue together after this division to the integrand of (9). In units $\sqrt m e^{-mF_0}$ their combined ratio has the following upper bounds.

* If $s\le.001$, for $s<u_0$ the ratio is at most $\sqrt v(.012E(u_0)+E(s))/.365$. For $s>u_0$ use $\sqrt v(.512E(u_0))/.365$. Both are below $2.8$.
* For $s>.001$ and $u_0\ge.0005$ both $E$ factors are at most $.001$, giving the bound $1.70\cdot.001/.12<2.8$.
* For $s>.001$ and $u_0<.0005$ there is no residue. The pole modulus is at most $1/.0005$ on the whole shifted contour. The integrated absolute error from (8) gives the bound $1.001(\sqrt{\pi/.3}+.80)/(.001\pi\sqrt m\cdot.12)<2.8$.

It suffices first to choose $u_0$ avoiding the countably many $s$ whose energy $X(s)$ is an atom of the restricted measure. For each such choice the pointwise upper bound applies almost everywhere to the real part of the original low-energy integral, which is integrable on the compact energy interval. Continuity then gives the same conclusion for all $u_0$ in the interval.

## Conclusion

Combining (9) with the paid boundary terms gives
$$
 R(1/Z(u_0))=\frac{H(u_0)}{W(u_0)e^{mF(u_0)}}
 \le (.72+2.8\sqrt{mb})B<.99.
$$
Here $1.001/1.4<.72$. The final strict checks by [shape.py](shape.py) are at the first endpoints of the rows since $\sqrt m B$ does not increase. In order they give upper bounds $.931,.904,.558,.866,.853$. For $t\ge1/Z(-b)=Z(1+b)$ the real gap bound is strictly below one since $(1-\gamma b)(1+b)>1$. For $t\le1/Z(3/4)<.81$ monotonicity of $G$ gives $R(t)\le.81^m+.99<1$. This contradicts the normalized maximum.

Undoing normalization, for every finite family $X_i$ of points separated by $r_0>0$, real weights $u_i$ and $t>0$,
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}
 \le \left(\frac{mq_0}{\pi r_0^2 t}\right)^m\sum_i u_i^2.
$$
The [periodic approximation and Gaussian limit](../../a15/slit.md#consequences) and Stirling then give the claimed gains by
$$
 -\log_2(\Delta_n)/n-\beta\ge
 \frac{-\log(1-\gamma b)+\log(2\pi m)/(2m)}{2\log 2}>
 \frac{\gamma b}{2\log 2}.
$$
Only the final linear lower bound is used in the table.

## Replay

From the repository root with python-flint installed run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in envelope reduced shape kernel
do
  taskset -c 13 venv/bin/python -B sprint/a55/wide/$f.py || exit 1
done
~~~

See [notch.log](notch.log), [envelope.log](envelope.log) and [reduced.log](reduced.log). The directed scripts check the arithmetic used in this proof.
