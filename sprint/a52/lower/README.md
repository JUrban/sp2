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
