# A polynomial loss for every single harmonic degree

We strengthen [the harmonic result](harmonic.md) to
$$
 \boxed{\quad\log\mathcal B_W(K,s,c)\ge -n\Lambda-O(\log n).\quad}
 \tag{1}
$$
This has no upper bound on the degree. Moreover, for the matrix
coefficients of [the latitude theorem](latitude.md) with $p_{\rm rows}$
ambient rows and $n\ge 2p_{\rm rows}+5$, the same argument gives
$$
 \boxed{\quad
 \log\mathcal B_W(K,s,c)\ge
 -n\Lambda+\alpha(\pi^2 n/6)^{1/3}
 -O\left(p_{\rm rows}\log(en/p_{\rm rows})+\log^2 n\right).\quad}
 \tag{2}
$$
Thus the Airy obstruction also survives this class of multipliers.
Both conclusions extend to mixtures with the threshold estimated
componentwise as in [the harmonic proof](harmonic.md).

## Reduction to small parameters

Keep the notation there, including $M=(n-1)/2$ and $x=a\tau$.
In the general case take $H_n$ from that proof.
In the row-restricted case use the exponential of the lower estimate
in (1) of [the latitude argument](latitude.md) for $H_n$.
In both cases
$$
 P((1-q)/2)^M\ge H_n
$$
for the initial kernel and all its polynomial tilts by nonnegative
powers with nonnegative coefficients. For the row restriction this
uses the preservation under tilting in [the spectral proof](spectral.md).
The exponential tilt in (13) of the harmonic proof, if needed, is
also allowed by polynomial approximation on the fixed sphere.
Also $\log H_n\le -n\Lambda+o(n)$.

It is enough to prove
$\log\mathcal B_W\ge\log H_n-O(\log n)$.
If it fails, choose a sequence with
$(\log\mathcal B_W-\log H_n)/\log n\to-\infty$.
Then $s\ge .13$, and $p\le\gamma$ eventually by the normalization
in [the harmonic proof](harmonic.md).
Its moment argument applies unchanged whenever $x$ is bounded below.
Thus $x\to0$, $\sigma<s$ and $s_0=s$ eventually.

## The range $M x^2/\log M\to\infty$

In this range we use the same moment argument with explicit errors.
Set $r=s-.005d$ with $d=1-s$.
As in the last part of [the harmonic proof](harmonic.md), eventually
$r>\sigma$ and
$$
 |W(t)|\le W(r)\quad (|t|\le r).
$$
By (5) there,
$W(r)/W(s)\le \exp(-Ma\log(s/r))\le\exp(-c_1 M x)$
for an absolute $c_1>0$, since $\tau=-\log s\asymp d$.
On $0\le u\le-\log r$,
$$
 0\le \Phi(u)-\Phi_M(u)\ll x/M.
$$
Indeed $2a(e^{2u}-1)=O(x)$ as $r\ge.12$ and $1-r\asymp d$.
The integrated comparison in the proof of (6) there now has the
square root bounded below by $1/2$ and the factor $e^{2u}-1=O(d)$
on the entire interval. Use
$\int_0^u (w_M+w'_M)\le 2a(u+1)$.
Consequently
$$
 \gamma\ge g,\qquad
 \overline W\le e^{MB+O(x)}\mathbb E |t|^{Mh}+c/2 .
$$
Here $g,h,B,A$ are exactly those of [the tangent lemma](tangent.md)
at the present $s$, and we used $c\ge W(s)\ge g^M$.

With the same $J,L,Y_j$ as in the harmonic proof this gives
$Y_0\ge g$ and $Y_J\le A+O(\log M/M)$.
The summability, discrete moment and integration estimates following
(10) there are uniform under these bounds. They yield
$$
 dh-O(1/M)
 \ \le\ \int_{Y_0}^{Y_J}\frac{d}{-v\log(1-d/v)}\,dv
 \ \le\ dh-.008x^2+O(\log M/M).
$$
This is impossible in the stated range.
Passing to a subsequence, it remains only to treat $M x^2=O(\log M)$.

## A pointwise comparison for small $x$

Put $\rho=Mw_M(\tau)$ and $D_*=W(s)s^{-\rho}$.
By (5) of [the harmonic proof](harmonic.md),
$$
 Ma\le\rho\le2Ma,\qquad
 0\le \log D_*\le M\tau(w(\tau)-a)\ll M x^2 .
$$
The last estimate follows from $2a(e^{2\tau}-1)=O(x)$ in the
formula for $w$. In particular $D_*\le n^{O(1)}$.
The function $\Phi_M$ is convex, hence its tangent at $\tau$
gives
$$
 W(t)\le D_* t^\rho\qquad(\sigma\le t\le1),\qquad
 W(s)=D_*s^\rho . \tag{3}
$$

For $t\ge0$ use
$D(t)=(t^\rho-s^\rho)/(t-s)$ with the continuous value at $s$.
Here $\rho\ge Ma\ge1$ need not be integral.
The function $\log D$ is convex in $\log t$ since
$$
 D(t)=\rho\int_0^1 (ut+(1-u)s)^{\rho-1}\,du.
$$
Each integrand is log convex in $\log t$ by Hölder, and another
Hölder inequality proves the claim after integration.
With
$$
 j=\left\lceil\frac{\log D(1)-\log D(s)}{-2\log s}\right\rceil,\qquad
 C_0=D_*D(s)s^{-2j},
$$
the chord comparison of [the spectral proof](spectral.md) gives
$$
 D_*(t^\rho-s^\rho)\le C_0(t-s)t^{2j}\quad(0\le t\le1).
 \tag{4}
$$
Also
$$
 C_0\le s^{-2}D_*\frac{1-s^\rho}{1-s}
      \le 2s^{-2}D_*\frac{1-W(s)}{1-s}.
$$
Indeed $\rho\le2Ma$ while $W(s)\le s^{Ma}$.
In particular $C_0(s-t)t^{2j}\le W(s)$ for $0\le t\le s$
by (4).

Take the smallest nonnegative integer $l$ satisfying
$$
 \left(\frac{1+\sigma}{1+s}\right)^{2l}\le1/2,\qquad
 (1+s)^{2l}\ge6,\qquad
 \frac4s(1-s/2)^{2l}\le\frac{d}{10n}.
$$
Then $b^{2l}\ge n^{-O(1)}$ for $b=(1+s)/2$.
In fact $s-\sigma\gg d$ eventually, since $s-.005d>\sigma$,
and therefore $l=O(1/d+\log(n/d))$, while $-\log b=O(d)$.

Write $H(t)=t^{2j}((1+t)/(1+s))^{2l}$.
On $t\ge\sigma$, (3) and (4) yield
$W(t)-W(s)\le C_0(t-s)H(t)$, since the added factor
is at most 1 below $s$ and at least 1 above.
For $|t|\le\sigma$, we have $|W(t)|\le W(s)/2$ eventually
by the comparison at $\sigma$ in the last part of the harmonic proof.
Thus the same inequality holds for $0\le t\le\sigma$ by the
first condition on $l$ and $C_0(s-t)t^{2j}\le W(s)$.
For $t=-u\in[-s/2,0)$ we still have $W(t)\le W(s)/2$,
using odd parity when $u\ge\sigma$.
Now $(s+u)/(s-u)\le3$, so the second condition on $l$ gives the
same inequality on this interval as well.

## Accounting for the negative tail

Use $U(t)=(W(t)-c)(1-W(s))/(1-c)$.
We have $U(t)\le W(t)-W(s)$ everywhere and $U(t)\le0$ for $t<-s/2$.
With $s'=s-d/(10n)$, the last condition on $l$ gives
$$
 \mathbb E U(t)\le C_0\,\mathbb E[(t-s')H(t)] .
$$
Indeed, as in [the spectral proof](spectral.md),
$$
 \mathbb E[(s'-t)H(t)\mathbf 1_{t<-s/2}]
 \le \frac4s\left(\frac{1-s/2}{1+s}\right)^{2l}
       \mathbb E[|t|^{2j+1}\mathbf 1_{t<0}]
 \le \frac{d}{10n}\mathbb E[H(t)\mathbf 1_{t\ge0}],
$$
where the last step uses nonnegativity of the odd moment.
This proves the assertion and positivity of its right side.

Tilt $K$ by $h_1(t)=t^j((1+t)/2)^l$, so $h_1^2=b^{2l}H$.
Equation (2) of [the spectral proof](spectral.md) gives
$$
 \mathcal B_W(K,s,c)\ \ge\
 \frac{s^2 b^{2l}}{2D_*}\frac{1-s}{1-s'}
       \frac{L_n(s)}{L_n(s')}\,\mathcal B(K_{h_1},s').
$$
The last two ratios together are bounded below by an absolute
constant and the remaining factor is $n^{-O(1)}$.
The ordinary angular bound at $s'$ is at least $H_n/(2\sqrt n)$
by the projection estimate and the price inequality.
This contradicts the assumed sequence and completes both claims.
