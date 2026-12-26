# A uniform obstruction for every single harmonic degree

We strengthen [the harmonic result](harmonic.md) to
$$
 \boxed{\quad\log\mathcal B_W(K,s,c)\ge -n\Lambda+\tfrac12\log n-O(1).\quad}
 \tag{1}
$$
The estimate has no upper bound on the degree.
We require $c\ge\sup_{[-1,s]}W$, or just $c\ge W(s)$ in the
principal range $s\ge\sigma$. This last version includes even
degrees. Moreover, for the matrix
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
For positive mixtures supported in the principal range the actual
threshold suffices, as detailed in [the antipodal proof](antipodal.md).

## Reduction to small parameters

Keep the notation of [the harmonic proof](harmonic.md), including $M=(n-1)/2$ and $x=a\tau$.
In the general case take $H_n$ from that proof.
In the row-restricted case use the exponential of the lower estimate
in (1) of [the latitude argument](latitude.md) for $H_n$.
In both cases
$$
 P((1-q)/2)^M\ge H_n
$$
for the initial kernel and all its polynomial tilts by nonnegative
powers with nonnegative coefficients. For the row restriction this
uses [polynomial tilting](spectral.md) and [antipodal doubling](antipodal.md).
The exponential tilt in (13) of the harmonic proof, if needed, is
also allowed by polynomial approximation on the fixed sphere.
Also $\log H_n\le -n\Lambda+o(n)$.

Use $D_n=\sqrt n\,e^{-n\Lambda}$ for the general case and
$D_n=H_n/(2\sqrt n)$ for the row-restricted case.
For every such kernel the ordinary projected estimate is at least
$c_0 D_n$ for an absolute $c_0>0$ by [the universal projection
proof](universal.md) or [the latitude argument](latitude.md),
respectively. It suffices to prove the same for the multiplier
quotient with a possibly smaller absolute constant.
If this fails choose a sequence with $\mathcal B_W/D_n\to0$.
Then $s\ge .13$ eventually, and $p\le\gamma e^{O(\log M/M)}$
by the normalization in [the harmonic proof](harmonic.md)
since $D_n/H_n$ is polynomially bounded.
Its moment argument applies unchanged whenever $x$ is bounded below.
Thus $x\to0$, $\sigma<s$ and $s_0=s$ eventually.

## The range $M x^2\to\infty$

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

With the same $J,Y_j$ as in the harmonic proof this gives
$Y_0\ge g$ and $Y_J\le A+O(1/M)$.
The moment and integration estimates following (10) there are
uniform under these bounds. Since $dh\le2x$, they yield
$$
 dh-O((1+x\log M)/M)
 \ \le\ \int_{Y_0}^{Y_J}\frac{d}{-v\log(1-d/v)}\,dv
 \ \le\ dh-.008x^2+O(1/M).
$$
This is impossible in the stated range since $1+x\log M=o(Mx^2)$.
Passing to a subsequence, it remains only to treat $M x^2=O(1)$.

## A pointwise comparison for small $x$

Put $\rho=Mw_M(\tau)$ and $D_*=W(s)s^{-\rho}$.
By (5) of [the harmonic proof](harmonic.md),
$$
 Ma\le\rho\le2Ma,\qquad
 0\le \log D_*\le M\tau(w(\tau)-a)\ll M x^2 .
$$
The last estimate follows from $2a(e^{2\tau}-1)=O(x)$ in the
formula for $w$. In particular $D_*=O(1)$.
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

Take the smallest nonnegative integer $l$ with
$(\sigma/s)^{2l}\le1/2$. Then $s^{-2l}=O(1)$ because
$s-\sigma\gg d$ eventually and $\tau=O(d)$.
For $u\ge\sigma$, (3) and (4) yield
$$
 |W(u)|-W(s)\le C_0 s^{-2l}(u-s)u^{2(j+l)}
$$
since the added factor $(u/s)^{2l}$ is at most 1 below $s$
and at least 1 above. For $0\le u\le\sigma$, we have
$|W(u)|\le W(s)/2$ eventually by the comparison at $\sigma$
in the last part of the harmonic proof.
The displayed inequality therefore continues to hold there by
$C_0(s-u)u^{2j}\le W(s)$ and the choice of $l$.

By parity $W(t)\le|W(|t|)|$ on $[-1,1]$.
Apply (3) of [the antipodal proof](antipodal.md) with $j+l$
in place of $j$, using
$C_0 s^{-2l}\ll(1-W(s))/(1-s)$.
This gives
$$
 \mathcal B_W(K,s,c)\gg \mathcal B(K_{j+l},s)\gg D_n,
$$
contradicting the assumed sequence and completing both claims.
