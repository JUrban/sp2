# Strict density gain from dimension $10^{11}$

Put $\beta=\frac12\log_2(2\pi/e)$ and let $\Delta_n$ be the unrestricted packing density of congruent balls in $\mathbb R^n$. For every integer $n=2m\ge10^{11}$,
$$
 -\frac{\log_2\Delta_n}{n}\ge\beta+2.54532\cdot10^{-7}.
$$
With only classical spherical-code bounds as packet input the gain is $1.10207\cdot10^{-7}$. Larger dimensions have stronger estimates below. These are finite statements using [the new envelope](envelope.md), [both packet estimates](packet.md), the [two-sided detour](../../lead/spectral/README.md), and a wider displacement of the left edge, proved here. The earlier threshold $2\cdot10^{12}$ is reviewed [separately](audit.md).

## Parameters and finite bounds

Use the stronger or classical-only detour parameters
$$
 (Y_0,c,D_0)=(2.17363,.3129091,2.070)
 \quad\text{or}\quad (2.18727,.3130743,2.084)
$$
respectively. Let $p=2/\pi$, $T=1/p$ and use
$$
 b=1.072076\frac{\pi c}{2\cosh^2(\pi Y_0)},\quad
 3\le A\le34,\quad d=A b,\quad \tau=m d^2\ge284,
$$
$$
 \kappa=.008+A\sqrt d,\qquad
 \gamma=1-\kappa-\frac{2.4A^3 b+16b+(2.41+\tfrac12\log\tau)/(m b^2)}{A-1},
 \qquad q_0=p(1-\gamma b).
$$
Here $A$ denotes the displacement multiplier, and $\tau$ uses the displacement $d$. Take $\gamma>0$. Then for every finite family $X_i$ of points separated by $r>0$, all real weights $u_i$ and $t>0$,
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}
 \le \left(\frac{m q_0}{\pi r^2 t}\right)^m \sum_i u_i^2 .
$$
Consequently
$$
 -\frac{\log_2\Delta_n}n\ \ge\ \beta+
 \frac{-\log(1-\gamma b)+\log(2\pi m)/(2m)}{2\log 2}.\tag{1}
$$
The following gains above $\beta$ are in units of $10^{-6}$, rounded down, valid from the indicated dimensions onward.

| Minimum $n$ | $A$ | Stronger gain | $A$ | Classical gain |
|---:|---:|---:|---:|---:|
| $10^{11}$ | 33 | .254532 | 34 | .110207 |
| $2\cdot10^{11}$ | 25 | .755082 | 28 | .613074 |
| $4\cdot10^{11}$ | 20 | 1.088830 | 21 | .946503 |
| $10^{12}$ | 14 | 1.365972 | 15 | 1.223248 |
| $2\cdot10^{12}$ | 11 | 1.496398 | 12 | 1.353501 |
| $4\cdot10^{12}$ | 9 | 1.583286 | 9 | 1.440431 |
| $10^{13}$ | 6 | 1.656104 | 7 | 1.512981 |
| $2\cdot10^{13}$ | 5 | 1.690768 | 5 | 1.547054 |

For higher dimensions use the strongest applicable bound, including [a55's detour](../../a55/detour.md).

## Normalization and contours

Normalize jointly over the Gaussian scale and weights as in [a15](../../a15/slit.md#normalization-and-packets). For a nonsingleton family the positive maximum exists by compactness of the nonnegative unit sphere and uniform vanishing at both scale endpoints. On the dilated points the maximum becomes one. For the maximizing weights write $f$ for the off-diagonal form, so
$$
 R(t)=t^mf(t),\quad \sup_{t>0}R(t)=1,\qquad
 G(t)=t^{-m}(1+f(1/t))=\int e^{-mtx}\,d\nu(x)
$$
with $\nu$ positive by Fourier inversion. Assume the new squared scaled gap $q\ge q_0$. Then $q>.6366$ and the real Gaussian operator bound holds with $M=1$ by entrywise absolute values.

Take $Z,D,P$ and the strip notation of [the crossed kernel](../../a15/README.md#notation). Take exactly the four-pair $U$, the two symmetric polygonal detours and retained banks of [the spectral proof](../../lead/spectral/README.md#tilt-and-domain) with its parameter called $A$ there equal to $\cosh(\pi Y_0)$. Extend left to $\Re w=-d$. Put $z=w+d$, $K=.88$ and
$$
 h(w)=U(w)-.008 b z-Kd^2\frac{z}{K\sqrt d+z},\quad
 F=D+h,\quad F_x=F-xZ,\quad X=F'/Z',\qquad
 W(w)=e^{w^2}\left(\frac{2d}{w+2d}\right)^2.
$$
The pole of the window lies strictly outside. The rational term in $h$ has nonpositive real part in the strip. Its real part decreases along each vertical above the real axis. As in the original crossing argument
$$
 H(w)=W(w)e^{m(D(1-w)+h(w))}f(Z(1-w))
 =W(w)\big(e^{mF(w)}G(Z(w))-e^{m(D(1-w)+h(w))}\big).
$$
Use the original upward orientation and $dw/(2\pi i)$ for vertical integrals. The contour justifications in [the slit proof](../../a14/slit.md#contour-integrals-and-reconstruction) still apply. In particular at fixed $m$ the Gaussian beats polynomial growth at the ends. For positivity and reciprocal growth of $\Re Z$ on the extension use [the explicit displaced formula](../../a41/slit.md#central-rectangle-and-tails) and reflection. The notch endpoints have bounded boundary values. The absolute vertical window integrals are at most one on the right and the banks or detours, where $\Re w\ge.46$ and each detour has length below one.

We have $2.26742\cdot10^{-6}<b<2.46902\cdot10^{-6}$ and $d<.000084$. The same detour proof gives $|U|<.0012$ and $\Re U\le0$ on the extension. The only required change there is $|\tan(\pi\Re w)|<.001$ at heights above $1.5$, still below $\tanh(1.5\pi)$. Below that height $|\sin(\pi w)|\le56$ is unchanged. The bounds $|U'|\le60b$ through height $1.5$ and $|U'|\le3b$ through $.51$ hold also on the corresponding Cauchy disks, directly from the trigonometric formula. In particular $|U'''|\le500b$ through height 1, $|U''|\le6b$ and $|U'''|\le24b$ through $.01$, and $|U'''|\le32b$ through $.025$ by disks of radius $.48$. For derivative estimates on disks crossing the strip edges the same formulas apply. At height up to $1.9$ the $.05$ disks retain $|U|<.0012$ by the original reflection or its direct bound $|\sin(\pi w)|/\cosh(\pi Y_0)<1/2$.

## Descent, minimum and curvature

The first three rational derivative bounds are $d^{3/2},2d/K,6\sqrt d/K^2$, bounded respectively by $.32b,.0002,.072$. In the right half the first two improve to $4K^2d^{5/2},16K^2d^{5/2}$. Since $|U'(s)|\le b$ on the real axis with sign that of $\cos(\pi s)$, we still have $|h'(s)|\le1.01b$, with $h'\le0$ on $[1/2,1]$.

Write $s\in[-d,1]$, $v=1-s$ and $x=X(s)$. The proof of [a41's vertical descent](../../a41/slit.md#vertical-descent-and-curvature) gives on the retained domain
$$
 F_x(s)-\Re F_x(s+iy)\ge v\begin{cases}
 .3y^2 & |y|\le.01,\\
 .008y^2 & .01\le|y|\le1,\\
 1/2000 & |y|\ge1.
 \end{cases} \tag{2}
$$
Indeed the unperturbed coefficients through $.01$ and 1 are $.31,.011$ by [the local gamma estimate](../../a43/gamma.md#a-uniform-local-drop) and a41, with perturbation loss at most $327b$ in both since the rational vertical change is favorable. On $s<0$, the unperturbed derivative lower bound $y/(1+y^2)-164d y$ for $0\le y\le1$ and the tail $(\log2)/2-26d$ suffice. At larger heights the loss is at most $.0013$, absorbed by $.011v$ for $v\ge.13$ and $.0048$ otherwise. On the entire central strip through height $1.9$, $|F_x'|\le16$ for every $0\le x\le p$, by the same Cauchy bound. The $.2$ tail margin relative to any real point in a41 persists for $0\le x\le p$ because $1+d<1.0001$, $2.2/(1+2.2^2)-8d>.35$, and $h(s)\ge-bd-.008b(1+d)-Kd^2>-10^{-6}$.

By (2), $Z'X'=F_x''\ge.6v$ at the real saddle, giving strict increase of $X$ and $X(1)\le p$. We have $F'(-1.01b)<0<F'(-.65b)$ by $D''(0)=1$, $|D'''|\le88$, $U'(0)=b$, $|U''|\le6b$ at small heights and $\kappa<.32$. Thus $s_0=X^{-1}(0)\in(-1.01b,-.65b)$ is the minimum of $F$. Integrating $U'\le b$ backwards, and using the first rational derivative bound, yields
$$
 F(s_0)\ge\tfrac12 s_0^2+(1-\kappa)b s_0-\kappa b d-16b^3
 \ge -\tfrac12(1-\kappa)^2 b^2-\kappa b d-16b^3 .\tag{3}
$$

For $v\ge1.4\sqrt b$ and $x=X(s)\ge0$, $F_x''(s)\le2.5v$. In fact for $s\ge1/2$ the error above $TP'(s)$ remains at most $87b$, and $P'\le Tv$ or $P'\le.7Tv$ when $v\le.02$ as in a41. For $0\le s\le1/2$ the error instead is at most $.0002+(6+38\cdot2.02)b<(2.5-T^2)/2$. For $s<0$ use $0\le x\le2.02b$ and $D''(s)\le1+88d$. Also $|F_x'''|\le88+300p+500b+.072<280$ up to height one for $0\le x\le p$ throughout the strip.

## Enlarging the displaced edge

I claim that on $\Re w=-d$,
$$
 |H/W|\le e^{mC},\qquad
 C=-(1-\gamma)b d-\tfrac12\gamma^2 b^2+2.4d^3.\tag{4}
$$
This is where using a variable $d$ helps. The real gap penalty nearly cancels a cost $d^2/2$. We retain its quadratic dependence on height to reduce the rational tilt needed for the cancellation.

Write $a_j(y)=\Re Z(1+j+iy)$ and $J_j(y)=\Re D(1+j+iy)-\log a_j(y)$ for $0\le j\le d$. Set $t=y^2/d$. By the real gap bound $I_+(x)=x-1-\log x$ for $x>1$ and zero otherwise, the log cost per $m$ is at most
$$
 J_d+\Re U(-d+iy)-d^2\frac{Kt}{K^2+t}-I_+(q_0a_d).
$$
As in [the displaced calculation](../../a14/slit.md#the-displaced-edge), $J_0=\partial_j J_0=0$ and $\partial_j^2 J_0\le1$. Also $a_j>.48$ for $|y|\le2$, $a_j>.98/|y|$ above 2 since $\tanh(\pi)/2-8d>.48$ and $\tanh(\pi)-5d>.98$. Thus the same $15000$ bound on the third derivative gives $J_d\le d^2/2+2500d^3$. For $|y|\ge.025$, discard $\Re U$ and the real gap penalty. The remaining cost divided by $d^2$ is at most
$$
 .5+2500d-K+K^3 d/.025^2<-1/A
$$
by $1/(1+x)\ge1-x$, replacing $b$ by its upper bound, and convexity after adding $1/A$ on $[3,34]$. Since $C\ge-bd$, this suffices.

Here are more precise derivative estimates. On $|w-1|\le.8$ we have $|D'|\le11$, $|Z|\le12$. On the circle these follow by writing $w=1+z$, using $|\sin(\pi z)|\ge\sin(.8\pi)$ and $|\tan(Tz)|\le\sinh(.8T)/\cos(.8T)$. The sine inequality follows by the chord bounds $|\sin(\pi x)|\ge|x|\sin(.8\pi)/.8$ for $|x|\le.8$ and $|\sinh(\pi y)|\ge\pi |y|$. Taylor at 1 gives
$$
 D'''(1)=\pi^2/3,\quad D^{(4)}(1)=7\pi^4/60,
 \qquad Z'''(1)=2T^3,\quad Z^{(4)}(1)=16T^5/5.
$$
For $|w-1|\le.0251$ use $|D^{(5)}|\le24\cdot11/.77^4$, $|Z^{(5)}|\le120\cdot12/.77^5$ by Cauchy. These show $|D'''|<4$, $|Z^{(4)}|<166$, $|Z'''|<10.3$, $\Re Z'''>0$ and $|Z''|<2.85$, starting at $Z''(1)=2T^3/3$. Thus $|Z'|<1.65$, $\Re Z'>0$ and $\Re Z>1.5$. Also $|Z''|<3.5$ on $|w-1|\le.05$ by the same calculation with radius $.74$.

For $|y|\le.025$ the first rectangle lies inside $|w-1|<.0251$. The last signs allow discarding two terms in the third derivative,
$$
 \partial_j^3 J_j=\Re D'''-a_j'''/a_j+3a_j'a_j''/a_j^2-2(a_j'/a_j)^3
 \le4+3\cdot1.65\cdot2.85/1.5^2 .
$$
Here primes on $a_j$ mean horizontal derivatives. Consequently $J_d\le d^2/2+1.8d^3$. Oddness of $U$ at zero and the bound $|U'''|\le32b$ give
$$
 \Re U(-d+iy)\le-bd+16bd(d^2+y^2)
$$
by integration from the imaginary axis. When $t\ge1.15$, the rational penalty already suffices since
$$
 .5+1.8d+16(d^2+.025^2)/3<K\cdot1.15/(K^2+1.15).
$$

For $0\le t\le1.15$,
$$
 \Re Z''(1+d+iy)\le2T^3/3+10.3d+83\cdot1.15d<.83\pi.
$$
Use $Z(1+d)\ge T(1+d)$ by the tangent formula and integrate vertically to obtain
$q_0a_d(y)\ge1+d-\gamma b(1+d)-.83y^2$. Put $h_0=1-\gamma b(1+d)/d\in[0,1]$. Since $I(1+x)\ge x^2/(2(1+x))$ for $x\ge0$,
$$
 I_+(q_0a_d)\ge\frac{d^2}{2(1+d)}(h_0-.83t)_+^2
 \ge\frac{d^2 h_0^2}{2(1+d)}-d^2(.83t-.83^2t^2/2).
$$
For the second inequality, $x^2-(x-.83t)_+^2$ is increasing on $[0,1]$ and $.83t\le1$. We have
$$
 d^2/2-\frac{d^2 h_0^2}{2(1+d)}\le d^3/2+\gamma bd-\gamma^2 b^2/2 .
$$
The remaining height losses are covered because
$$
 (.83+16b-.83^2 t/2)(K^2+t)\le
 \frac{(.83+16b+.83^2 K^2/2)^2}{2\cdot .83^2}<K.
$$
Together $1.8+.5+16b<2.4$ gives (4).

## Right edge and banks

Put $x_*=X(1-1.4\sqrt b)$. By $|h'|\le1.01b$, $Z'(1-v)\ge T-38v$ and $.5v^2\le p-P(1-v)\le.55v^2$ for $0\le v\le.01$,
$$
 0<p-x_*\le (.55\cdot1.4^2+1.01/(T-38\cdot1.4\sqrt b))b<1.76 b.
$$
The [dual excess](../../a12/poisson.md#high-energy-cutoff) on $[x_*,p]$ is bounded above by
$$
 \int_{x_*}^p 1.58\sqrt{2(p-x)}\,dx < 3.49 b^{3/2}
$$
since $x_*>1/1.58$ and $1.76b<.5\cdot.01^2$. On the right $\Re h\le-.008b$, whose magnitude exceeds $(3.49+1.5)b^{3/2}$. The [polynomial envelope](envelope.md) therefore bounds the absolute contribution to $H/W$ from $x>x_*$ and the subtracted term by $(m^2+3)e^{-1.5mb^{3/2}}$ as in [a55](../../a55/crossing.md#other-boundaries). This includes the tail where $x\ge1$ by the unrestricted bound 2 of a15.

By [the reduced packet threshold](packet.md), the symmetric detour argument gives $|H/W|\le m^2e^{-.46\cdot.008mb}$ on the four arcs and four retained banks. Indeed the tilted derivative changes neither the detour geometry nor the spectral packet. The real part of $U$ pays at most the available packet margin, the diagonal costs at most one, the rational summand of $h$ has nonpositive real part and $\Re z\ge.46$. Since $.46\cdot.008b>1.5b^{3/2}$, all these contributions together with the right-edge costs above integrate to at most $.001 d e^{mC}$ by
$$
 10m^2e^{-m(1.5-34\sqrt b)b^{3/2}}<.001d,
$$
using $C\ge-34b^2$ and the first dimension. On the left,
$$
 \int_{\Re w=-d}|W(w)|\frac{|dw|}{2\pi}\le
 e^{d^2}\int_{\mathbb R}\frac{4d^2}{d^2+y^2}\frac{dy}{2\pi}
 =2d e^{d^2}<2.001d.
$$
Thus the absolute boundary costs other than the low energies are at most $2.002d e^{mC}$.

## Low-energy kernels

For $0\le x\le x_*$ write $s=X^{-1}(x)$, $v=1-s\ge1.4\sqrt b>.0021$, $\ell=(mv)^{-1/2}$ and $a=F_x''(s)/(2v)\in[.3,1.25]$. We will use the following bound
$$
 K_m^h(x):=\int_{\Re w=1} W(w)e^{mF_x(w)}\frac{dw}{2\pi i}
 \ge B_s\ell W(s)e^{mF_x(s)},\quad
 B_s=\begin{cases}.37&s\le.001,\\.20&s>.001.\end{cases}\tag{5}
$$
Keep the dependence on $s$ because the residue estimate below has its greatest cost near $s=0$.

Move the central vertical between heights $\pm1.9$ to $s$. For $|y|\le.01$ and $v\le.05$, improve (2) to $.65vy^2$ by $\Re Z'(s+iy)\ge T-3.5v-150y^2$, $\Im P\ge vy$, and the loss $327bvy^2$. For the Taylor remainder through $.001$ use
$$
 |F_x'''(s+iy)|\le J:=1.75+300v^2+2500\sqrt{v^2+10^{-6}} .
$$
Indeed $p-x\le v^2+2.02b$ and $(D-xZ)'''(1)=-2T^2/3+(p-x)Z'''(1)$. Now use the Cauchy bound $2500$ on $(D-xZ)^{(4)}$ as in the envelope, together with $|h'''|\le24b+.072$.

Divide by $\ell W(s)e^{mF_x(s)}/(2\pi)$ and compare with
$$
 \int_{\mathbb R}e^{-au^2}\left(1+\frac{i\ell u}{s+2d}\right)^{-2}du .
$$
The rational factor has modulus at most one. For $|y|=|\ell u|\le.001$ both exponentials have modulus at most $e^{-gu^2}$ where $g=.65$ when $v\le.05$ and $.3$ otherwise. Integrating the Taylor comparison $(2.1\ell|u|+\ell^2u^2+Jm\ell^3|u|^3/6)e^{-gu^2}$ costs at most
$$
 7\ell+6\ell^2+\frac{1}{6g^2}\left(\frac{1.75}{\sqrt{mv^3}}+\frac{303}{\sqrt m}
 +2500\sqrt{\frac1{mv}+\frac{10^{-6}}{mv^3}}\right)<.15,
$$
by $\sqrt v<1.01$ and the lower bounds $.0021,.05$ on $v$ in the two cases. For $s\le.001$ use $v\ge.999$ and $|F_x'''|\le280$ instead to get cost below $.003$.

Writing $r=1/\ell$, (2) bounds the remaining central vertical after division by $3.8r e^{-3\cdot10^{-7}r^2}$. The Gaussian tail is at most $e^{-3\cdot10^{-7}r^2}/(.0003r)$, so their sum is at most $4r e^{-3\cdot10^{-7}r^2}<10^{-5}$. The connectors and original outer tails cost at most $100\sqrt m\,d^{-2}e^{-.2m}<10^{-5}$ using $W(s)\ge d^2$ and $|W(w)|\le4 e^{1-y^2}$ on the whole strip. These bounds decrease as the dimension increases.

The real part of the comparison integral is at least $(1-5\ell^2/(s+2d)^2)\sqrt{\pi/a}$ by $\Re(1+iz)^{-2}\ge1-3z^2$ for real $z$. For $s>.001$ the fraction retained exceeds $.95$ by $mv>1.05\cdot10^8$. For $s\le.001$ it exceeds $.993$ by $s+2d\ge(2-1.01/3)d$, $v\ge.999$ and $\tau\ge284$. Here $a<.55$ by
$$
 F_x''(s)\le1+88\cdot.001+6b+.0002+38\cdot2.02b
$$
using $Z''(s)\ge0$ for $s\ge0$ and $x\le2.02b$ for $s<0$. These estimates give (5) since
$$
 .95\sqrt{\pi/1.25}-.151>2\pi\cdot.20,\qquad
 .993\sqrt{\pi/.55}-.004>2\pi\cdot.37.
$$
Conjugation ensures reality. Integrating $H$ around the full cut strip and using the other boundary bounds gives
$$
 \int_{[0,x_*]} B_s\ell W(s)e^{mF_x(s)}\,d\nu(x)\le2.002 d e^{mC}.\tag{6}
$$
The contour shifts for (5) occur only after the orders of integration are exchanged on the original right edge, justified by finite mass at low energies and the Gaussian decay.

## Reconstruction

For $-d\le s\le1$ let $E(s)=e^{m(F(s_0)-F(s))}/W(s)$. Then
$$
 E(s)\le1.003,\qquad E(s)\le.001\quad(s\ge.001).
$$
Indeed on $[-d,.001]$, $F''\ge1-88\cdot.001-6b-.0002>.9$. Using $1/W(s)\le e^{s/d}$ and $s_0<0$ gives $E(s)\le\exp(1/(1.8\tau))<1.003$ by completing the square. For $s\ge.001$ use $F(s)\ge F(.001)$ and $W(s)\ge d^2$.

Use Cauchy's formula at real $u\in[-b,3/4]$ with pole factor $(w-u)^{-1}$. On the controlled boundary pieces it costs at most $1/(d-b)\le3/(2d)$. For each low energy on the right, move only the central part of its integral as in [the smaller-displacement proof](../../a55/crossing.md#reconstruction-at-the-smaller-values-of-tau). Write $\delta=.5/\sqrt m<.03d$. If $|s-u|\ge\delta$ use the line $s'=s$. Otherwise take $s'=s-\delta$ for $s<u$ and $s'=s+\delta$ for $s\ge u$. The lines stay within the strip since $s\ge-1.01b$ and a displacement implies $v>.24$. The residue occurs precisely for $s<u$, and the shifts are measurable in $x$.

The shifted integral including connectors and the two tails costs at most
$$
 .93\sqrt m\,\ell W(s)e^{m F_x(s)} .\tag{7}
$$
Indeed $|W(s'+iy)|\le1.04 W(s)e^{-y^2}$ by $s+2d\ge(2-1.01/3)d$ and $\delta<.03d$. For absolute heights through 1 the horizontal loss at a displacement is at most $140\delta y^2+31\delta^2$ by reality, $F_x'(s)=0$, $|F_x'''|\le280$ and $|F_x''|\le18+38p+120b+.0002<62$. Through $.001$ replace 31 by 1.5 using $F_x''(s)\le2.5v$ and $280(.001+\delta)<.281$. Thus the remaining drop through $.001$ is at least $.298 v y^2-1.5\delta^2$. The pole factor under $y=\ell t$ costs at most $2\sqrt m\sqrt{1+d}/\sqrt{1+4t^2}$. The Gaussian integral against $(1+4t^2)^{-1/2}$ is bounded by the integral against the same weight over the centered interval of length $L=\sqrt{\pi/.298}$ because the Gaussian has mass $L$ and height at most one. Therefore the cost in (7) from these heights is at most
$$
 \frac{1.04e^{.375}}{\pi}\sqrt{1+d}\operatorname{arsinh} L<.92.
$$
From $.001$ to $.01$ the displaced loss preserves drop $.298vy^2$ since $140\delta+31\delta^2\cdot10^6<.002\cdot.24$. From $.01$ to 1 this leaves $.006vy^2$ by (2). From 1 to 1.9 use $16\delta<.0002\cdot.24$ to retain $.0003v$. The undisplaced drops are stronger. The combined cost of these ranges in (7) is at most $4\sqrt{mv}e^{-.298\cdot10^{-6}mv}<10^{-5}$. The same connectors and original tails as in (5) carry at most the additional pole factor $2\sqrt m$. This proves (7).

After division by $W(u)e^{mF(u)}$, a residue costs $e^{-mx Z(u)}\le e^{m(F_x(s)-F(s))}$ since $Z$ is increasing. For each low energy combine this with (7). The cost relative to the integrand of (6) is at most
$$
 \sqrt m\, e^{-mF(s_0)}\frac{.93 E(u)+\sqrt v E(s)}{B_s}
 \le5.25\sqrt m\,e^{-mF(s_0)} .
$$
For $s\le.001$ use $B_s=.37$, and for $s>.001$ use $B_s=.20$ and $E(s)\le.001$. This joint estimate avoids paying the largest residue factor at the smallest kernel coefficient.

Consequently
$$
 R(1/Z(u))=\frac{H(u)}{W(u)e^{mF(u)}}\le
 (3.02+5.25\cdot2.002\sqrt\tau)e^{m(C-F(s_0))}
 \le11\sqrt\tau e^{m(C-F(s_0))}.
$$
By (3) and (4),
$$
 \frac{F(s_0)-C}{b^2}\ge
 (1-\kappa-\gamma)\left(A-\frac{1-\kappa+\gamma}{2}\right)-2.4A^3b-16b
 \ge \frac{2.41+\tfrac12\log\tau}{mb^2}.
$$
This gives $R(1/Z(u))\le11e^{-2.41}<.99$. Since $1-\gamma>.008$, $q_0Z(1+b)\ge(1-\gamma b)(1+b)>1$. Hence the real gap bound is strictly below one on $t\ge1/Z(-b)$. For $t\le1/Z(3/4)<.81$ monotonicity of $G$ gives $R(t)\le.81^m+.99<1$. This contradicts the normalized supremum one.

## Passage to density and endpoint checks

Undoing the scaling and taking absolute values of weights gives the asserted finite Gaussian inequality, with singletons immediate. The [periodic approximation and Gaussian limit](../../a15/slit.md#consequences) yield
$$
 \Delta_n\le\frac{(m q_0/4)^m}{\Gamma(1+m)}
 \le \frac{(e q_0/4)^m}{\sqrt{2\pi m}}
$$
by Stirling's lower bound, giving (1).

For fixed $A,b$, $\gamma$ increases with $m$. The whole increment in (1) increases as well. In fact its derivative multiplied by $2m^2\log 2$ is bounded below by
$$
 \frac{1.91+\tfrac12\log\tau}{b(A-1)}-\frac{\log(2\pi m)-1}{2}.
$$
This increases in $\log m$. At $m=\max(5\cdot10^{10},284/d^2)\le6.2\cdot10^{12}$ it is positive by $\tau\ge284$ and $b(A-1)<.000084$. Thus [results.py](results.py) only needs to check the first dimension in each row. At $10^{11}$ the Stirling term contributes over $1.909\cdot10^{-10}$ bits per dimension.

## Replaying the arithmetic

From the repository root run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for check in envelope packet wide results
do
  taskset -c 12 venv/bin/python -B sprint/a52/lower/$check.py || exit 1
done
~~~

The scripts use the [integer enclosures](../enclose.py) and [directed logarithms](../product/scalar.py) from the two earlier reviews. The endpoint proof checks both sides of each rounding interval in the table. [The other checks](audit.md) cover the inputs reused from the $2\cdot10^{12}$ argument. These arithmetic checks accompany the analytic proof and do not formally verify it.
