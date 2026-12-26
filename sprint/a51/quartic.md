# Finite quartic Laguerre packet

Under the [same hypotheses and notation](README.md) with $m\ge10^{14}$
and squared separation $.6366$, the [quartic method](../a42/quartic.md)
gives
$$
 |z-i|^m\|A_z\|_{2\to2}\le 9 M^{3/4}
 \qquad(D=\Im z/\Re z\ge D_0,\ |z|=1,\ \Re z,\Im z>0)
$$
at $D_0=2.0875$ using finite orthogonal-group cap bounds or $D_0=2.1025$
using only the classical codes. In particular these cover $2.09$
and $2.11$ respectively.

The key change at this dimension is a direct estimate on the third
derivative at the coefficient saddle using the four roots. The original
Cauchy remainder $4\cdot100^3/(.04^3\sqrt m)$ in [the quartic
proof](../a42/quartic.md#a-uniform-coefficient-bound) is too big at $m=10^{14}$. We also
rescale the quartic and lower the degree of coefficient extraction
to reduce the reciprocal cost. The checks use Arb in [quartic.py](quartic.py)
and [check.py](check.py).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 11 venv/bin/python -B sprint/a51/check.py
taskset -c 11 venv/bin/python -B sprint/a51/quartic.py
~~~

## Positivity estimate

Let
$$
 k=\lfloor .999m\rfloor,\quad j=\lfloor .09m\rfloor,\quad
 \alpha=k/m,\quad \nu=j/m,\quad r_0=\alpha/(1+\alpha),\quad
 Q(z)=1+33(z-1/2)^4.
$$
We claim for $Y\ge0$
$$
 [z^k]e^{zY}Q(z/(2r_0))^j\ge .13\,Y^k/k!.
 \tag{1}
$$
By the substitution $z=2r_0 w$ we need only prove the corresponding
inequality for $[w^k]e^{wT}Q(w)^j$ and $.13\,T^k/k!$, where
$T=2r_0Y$. At $T=0$ both sides vanish since $4j<k$.

For $T>0$ choose a minimum of $r^{-k} e^{rT}Q(r)^j$ on $r>0$,
which exists since this expression tends to infinity at both ends.
Set
$$
 a=rT/m,\qquad d=r-1/2,\qquad b=rQ'(r)/Q(r),\qquad
 B=r\sup_{v\ge d^2}\frac{66v}{1+33v^2}.
$$
Then $a+\nu b=\alpha$ and $b+B<11$. To see the latter, for $d\le0$
use $b\le0$, $B\le\sqrt{33}/2$. On $[0,33^{-1/4}]$ both terms are
increasing, since $d^3/(1+33d^4)$ is increasing there and
$B=r\sqrt{33}$. Above this interval, including its endpoint,
$b+B=132 r^2 d^2/(1+33d^4)$. Its comparison with 11 is equivalent to
$21d^4-12d^3-3d^2+1>0$, checked at the minimum on $d\ge0$,
$d=(3+\sqrt{23})/14$.

On $w=re^{i\theta}$ write $u=1-\cos\theta$. The normalized
coefficient integrand
$$
 J(\theta)=e^{m(a(e^{i\theta}-1)-i\alpha\theta)}
           \left(\frac{Q(w)}{Q(r)}\right)^j
$$
satisfies $|J|\le e^{-.008mu}$, since
$$
 \log |Q(w)/Q(r)|\le
 \log\frac{1+33(d^2+ru)^2}{1+33d^4}\le Bu,
 \qquad a-\nu B=\alpha-\nu(b+B)>.008.
$$
For each root $\zeta=1/2+33^{-1/4} e^{(2l+1)\pi i/4}$,
$r/|r-\zeta|\le|\zeta|/|\Im\zeta|<2.95$ by minimizing
$|1-\zeta/r|$. In particular $|b|\le12$ and $a<2.1$.
For $|\theta|\le100/\sqrt m\le10^{-5}$ we have
$|w/(w-\zeta)|\le3$. If $p=w/(w-\zeta)$ then $p'=ip(1-p)$.
Thus the first three derivatives of $\log(w-\zeta)$ have moduli
at most $3,12,84$ respectively, by $|p(1-p)(1-2p)|\le84$.
For $f=m^{-1}\log J$ on this real interval with $f(0)=0$,
we obtain
$$
 f'(0)=0,\qquad |f''|\le 2.1+4\nu\cdot12<7,\qquad
 |f'''|\le 2.1+4\nu\cdot84<33.
$$
Here $f''(0)$ is real by conjugate symmetry.
For $|t|\le100$ the phase of $J(t/\sqrt m)$ therefore has
absolute value at most $33\cdot100^3/(6\sqrt m)<.56$.
Its real part is positive there, and exceeds
$e^{-7/8}\cos(.56)>.35$ when $|t|\le1/2$.
On $100\le|t|\le\pi\sqrt m$ the modulus is at most
$e^{-At^2}$ where $A=.008\cdot 2/\pi^2$. The integral of this
majorant over $|t|\ge100$ is at most $e^{-10000A}/(100A)<.001$.
Hence the normalized circle integral is at least
$.349/(2\pi\sqrt m)$. Restoring
$r^{-k}e^{rT}Q(r)^j\ge(eT/k)^k$ and using
$k!\ge\sqrt{2\pi k}(k/e)^k$ proves (1).

## Fourier bound and packet costs

Set $c=(D_0-1)/2$, $s=c/(1+\alpha)$,
$L=\Gamma(m+k)/(\Gamma(m)\Gamma(k+1))$,
$p_t(y)=t^{-m}K_{1/t}(y)$. Take
$$
 p(y)=\frac{p_s(y)}L[z^k]e^{z\pi\|y\|^2/s}Q(z/(2r_0))^j,
 \qquad
 \psi(v)=\int p(y)e^{2\pi i\langle y,v\rangle}\,dy.
$$
This nonnegative density need not have mass one. By (1) and the
[Stirling estimates](README.md#audit-of-the-laguerre-estimates-and-identities)
we have
$$
 \int p_c^2/p\le
 \frac{\exp(1/(6m(1-\alpha)))}{.13\sqrt{1-\alpha^2}}<175,
 \qquad L\ge e^{mH(\alpha)}/(4\sqrt m).
$$
By Gaussian integration $L\psi(v)$ is the $k$th coefficient of
$(1-z)^{-m}\exp(-msR/(1-z))Q(z/(2r_0))^j$ with $R=|v|^2$.
On $z=r e^{i\theta}$ for $0<r<1$, put
$$
 W=-H(\alpha)-\alpha\log r-\log|1-z|+\nu\log|Q(z/(2r_0))|,
 \quad C=s\Re(1/(1-z)).
$$
The Cauchy bound is
$|\psi(v)|\le4\sqrt m\int e^{m(W-CR)}d\theta/(2\pi)$
on $[-\pi,\pi]$.

At $r=r_0$ set $J_0=2\alpha(1+\alpha)>3.99$, $u=1-\cos\theta$.
Then
$$
 W\le -\tfrac12\log(1+J_0u)+\nu\log(1+8.25u^2),
 \qquad c-C=\frac{c\alpha(1+2\alpha)u}{1+J_0u}.
$$
Since $\log(1+8.25u^2)\le\sqrt{8.25}u$ by the derivative bound
and $\log(1+3.99u)/u$ decreases, $W\le-.28u$ on $[0,2]$.
Integrating with $u\ge2\theta^2/\pi^2$ gives $|\psi(0)|<5$, hence
$|\psi|<5$ by positivity. Also $W+.45(c-C)\le0$. For $u\le.5$
use the log ratio at $.5$, and for $u\ge.5$ use
$.45(c-C)\le.45\cdot.56\cdot3u/(1+3.99/2)<.28u$.
This gives $|\psi(v)|\le4\sqrt m e^{-mcR}$ when $R\le.45$.

Use [the audited packet proof](README.md) with this new $p$.
The mixed identity is unchanged, and
$\|F\|^2\le350M\ell^{-m}\|A_z u\|_4^4$, writing $u$ now for
the input vector. In $\|H\|^2$ the short part has Schur cost at
most $5+e^{-.006m}$, using the bound 5 for the possible single point
below $.15$, and the radial exponents with $c>.543$ below $-.007$
from $.15$ to $.45$. Thus it costs at most
$11M^2\ell^{-m}\|u\|_4^4$.

For the long part choose $r=1.47r_0$. Apply the opposite residual
bound inside the circle integral, at
$h=C+(D-D_0)/2+(1+\ell)/4$, $\kappa=h+(1+\ell)/4$.
It suffices as before to take $D=D_0$. For $D_0=2.104$ take the
four classical caps, and for $D_0=2.089$ take the first three
classical plus $.65,.75$. The same partial summation requires the
three types of exponents
$$
 W+\log(\kappa/h)+.013-.45 h^2/\kappa,\qquad
 W-\log h+e-I_-(\kappa Y),\qquad
 W-\log h+e_{\rm last}
$$
for radii through $.337$, finite cap intervals with error $e$ and
upper endpoint $Y$, and the infinite interval. Here
$I_-(x)=x-1-\log x$ for $0<x<1$ and zero otherwise.

The script bounds all three exponents above by $-10^{-5}$ with
$0<C$ and $\kappa<2$, using adaptive dyadic subdivision of
$u=1-\cos\theta\in[0,2]$. It computes the quartic modulus squared
by expansion, using $z/(2r_0)=.735e^{i\theta}$. The enclosures
$|\alpha-.999|,|\nu-.09|\le1.1\cdot10^{-14}$ include the full
rounding errors. Thus the bound survives the radial prefactors,
the factor 8 from the residual and path estimates, and $4\sqrt m$
in the Cauchy bound, all together below $10^9m^5<e^{10^{-7}m}$.
The long part is below one unit of $M^2\ell^{-m}\|u\|_4^4$.
Together $\|H\|^2\le12M^2\ell^{-m}\|u\|_4^4$. Cauchy–Schwarz
and the spectral radius argument give the stated result since
$350\cdot12<9^4$.

## Adjusted circles and code choices

For the strongest versions in the introduction, make the following
substitutions in the long part. Write $a_*=r/(2r_0)$ and denote the
classical caps through $.52$ by C3, those through $.583$ by C4.
All rows use the same coefficient and the same short part.

| $D_0$ | $a_*$ | caps |
|---:|---:|---|
| 2.1025 | .748 | C4 |
| 2.092 | .748 | C3, $.65,.6920375$ |
| 2.0875 | .73875 | C4, $.65,.6920375,.72,.82$ |

The $.72$ row has error $.00051$ and uses the same three-row
construction in [the finite cap proof](README.md#the-two-additional-caps).
Its vectors are specified in [quartic.py](quartic.py), which checks
the spectral margin and entropy bound at width $30000$. The other
extra rows use the [same cap errors and vectors](README.md#sharper-thresholds-using-the-same-packet)
as before. Thus $2.092$ only needs the one-row version beyond the
classical bounds. For each of these three new rows the interval proof
checks $r<1$, $c>.543$, $\ell<.23$, the short exponents below $-.007$,
and the long exponents below $-10^{-5}$ by replacing $.735$ with $a_*$
in the quartic evaluation. All polynomial costs are still below
$10^9m^5$, proving the claimed extensions.
