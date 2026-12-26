# Audit of the gamma and slit conversion

This checks the route from the [Gaussian operator](README.md) through
[the revised conversion](../a32/improvements.md) using the
[gamma integral](../lead/exponent/gamma.md), [localized contour](../lead/exponent/finite.md)
and [strip descent](../a12/descent.md). It requires neither an
asymptotic dual estimate nor a uniform bound on the number of centers.
[conversion.py](conversion.py) gives independent Arb checks of the
scalar inequalities for $Y_0=3.93656$, $c=.318242$. The estimates below
are a mathematical audit of the analytic steps. They have not been
verified in a proof assistant.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 2 venv/bin/python -B sprint/a40/conversion.py
~~~

## Starting data

For a fixed finite separated set of at least two points take the
joint maximum $M_0$ of $t^m$ times the off-diagonal Gaussian form over
$t>0$ and **all** nonnegative real Euclidean unit vectors. Uniform decay
at 0 and infinity gives a positive maximum. Scaling every point by
$M_0^{1/(2m)}$ makes the new maximum 1 and the packet constant $M=1$
at every weight. Write $q$ for the scaled gap $\pi r^2 M_0^{1/m}/m$,
and use maximizing weights $u$. Their off-diagonal sum $f$ is a positive
Laplace transform with this gap, and Fourier inversion gives
$$
 G(z)=z^{-m}(1+f(1/z))=\int e^{-mzx}\,d\nu(x)
$$
where $\nu$ is the pushforward of
$|\sum u_j e^{2\pi i\langle \xi,X_j\rangle}|^2d\xi$ under
$x=\pi\|\xi\|^2/m$ using the scaled points. The principal branch of the
power works on $\Re z>0$, including half-integral $m$. For $a=\Re z>0$
the bounds are $G(a)\le1+a^{-m}$ and
$a^m |f(z)|\le e^{-m I_+(qa)}$, by extracting the exponential beyond
$a=1/q$. Here $I_+(v)=v-1-\log v$ for $v>1$ and zero otherwise.

Use $p=2/\pi$, $T=1/p$ and the slit notation $D,Z,P$ in the rest of
this note. In particular $P=w/Z$, $D'=P Z'$ and $D(0)=0$.
Reflection gives $Z(1-w)=1/Z(w)$ and
$D(w)-D(1-w)=\log Z(w)$ by differentiation and comparison at $1/2$.
On $1+iy$, $Z=(1+iy)a(y)$ with $a(y)=\tanh(Ty)/y$,
$\Re D=\log a(y)$, $P=1/a(y)$, and
$\Re D(iy)=-\log(1+y^2)/2$.
These follow directly from the formulas on the boundary.
On the strip $0\le\Re w\le1$, $\Re Z>0$ and all integrals below
are absolutely convergent at fixed $m$ before any comparison of
exponents. At large $|y|$, $\Re Z$ and $e^{\Re D}$ are comparable
to $1/|y|$, uniformly on the strip by the tangent formula and $D'$.
On the slight enlargement needed later the same comparisons hold.

## Unperturbed contour

I checked the derivative estimates in the strip descent proof. On
$-1/2\le\Re w\le3/2$ use $|Z|\le3$, $|D'|\le7$ by the maximum principle
from the two edges and the limits at infinity. Cauchy estimates on
radius $.4$ give $8,38,300$ for the first three derivatives of $Z$,
$18,88$ for the next two derivatives of $D$, and
$|(D-xZ)^{(4)}|\le4000$ for $0\le x\le p$.
The signs $\Re Z'>0$ and $\Im Z'>0$ for positive heights follow from
the boundary formulas, conjugation and the harmonic minimum principle.
On the left edge the needed hyperbolic comparison at $0<y<1$ follows
termwise from $\sinh(\pi y)/(\pi y)<(1+y^2)/(1-y^2)$. The lower
bound on $\Re Z'$ at $|y|\le2$ on the edges is $.01$, from
$p/25$ and $T/\cosh^2\pi$. The comparison by the harmonic product
of cosine and hyperbolic cosine gives $.005$ at $|y|\le1$ inside.
Taking $y\downarrow0$ in $\Im Z'/y$ gives $Z''\ge0$, whence
$p\le Z'(s)\le T$ for $s\in[0,1]$.

Write $v=1-s$ and $F_x^0=D-xZ$. For $x=P(s)$ the $y$ derivative
of the vertical drop is $\Im[(P(s+iy)-P(s))Z'(s+iy)]$.
The real and imaginary parts of $P(s+iy)-P(s)$ are nonnegative
for $y>0$ by the trigonometric identities in the descent proof.
For $y\le1$ its imaginary part is bounded below by
$vy(5y^2+2v^2)/(11y^2+5v^2)\ge.4vy$.
Thus the drop is at least $v\min(y^2,1)/1000$. On $|y|\le.001$
it is at least $.1vy^2$ since $\Re Z'\ge p-.038$. For smaller
$x$ the drop can only increase since $\Re Z(s+iy)\le Z(s)$.
At heights at least 1 one can also use $1/20000$ independently
of $v$. For $v\ge.05$ this follows already, and otherwise compare
at height 1 with $s=1$. The drop at 1 on that edge is at least
$(1-p)^2/2$, and the cost of changing $s$ is at most $9v^2$.
Indeed $D'\le1$ on $[0,1]$, $0\le p-P(s)\le v^2$, and in the
horizontal integral the only adverse term is bounded by
$\int_s^1 2(1-r)\cdot 8\,dr$ from $\Im P(r+i)$ and $|Z'|$.
For $-2b\le s<0$ comparison with the drop at zero loses at most
$164|s|y$ in the derivative up to height one and $26|s|$ in the
drop beyond one. These follow by integrating $D'''$ on the
rectangle, using $|P(s)|\le2|s|$, and applying the stated bounds
on $Z''$, $D'$ and $Z$.

## Revised gamma estimate

Here $k=64$, $h=2m^{-1/3}$ and $L=k/h=32m^{1/3}$.
For $0\le x\le p$ let $B(x)=x Z(\sigma)-D(\sigma)$ at
$P(\sigma)=x$, the negative minimum of $F_x^0$ on $[0,1]$ by
monotonicity of $P$ and positivity of $Z'$. Use
$$
 W_g(w)=\frac{e^{L(1-w)}}{(1+(1-w)/h)^k},\qquad
 K_g(x)=\int_{\Re w=1} W_g(w)e^{m F_x^0(w)}\frac{dw}{2\pi i}.
$$

**Dual reduction.** For $1\le C\le2$ the crossing identity is
$$
 C^{-m} e^{mD(w)}G(Z(w)/C)
 =e^{mD(1-w)}(1+f(CZ(1-w))).
$$
Integrate with $W_g$, moving just the $f$ term to the left edge.
The two boundary estimates are 1 and $e^L$, respectively, by the
boundary values and $|W_g|\le e^{L(1-s)}(1+y^2/h^2)^{-32}$. Horizontal
closures vanish. The contribution from $x\ge1$ on the dual side
is bounded absolutely by 2 using
$a^m\int_{[1,\infty)}e^{-max}\,d\nu\le2$ for every $a>0$.
For $a>1$ compare with $G(1)$ and use $a e^{1-a}\le1$.
For $x>0$ the pointwise absolute bound on $C^{-m}K_g(x/C)$ is
$(ex)^{-m}$ by the maximum in $a$. Thus it suffices to obtain

* $K_g(x)\ge.001m^{-1/2}e^{-mB(x)}$ on $[0,p]$,
* $\int_1^2 C^{-m}K_g(x/C)\,dC/C\ge .1(ex)^{-m}/m$ on $[p,1]$.

Integrating first in $C$ bounds the envelope on $[p,1]$ by $40m e^L$,
since the contribution from $[0,p)$ is nonnegative. Then set $C=1$
to bound the other part. Their sum is at most $m^2 e^L$.
There is no need to assume zero boundary mass.

**Dilation.** In $J(x)=\int_0^x(et)^m K_g(t)\,dt/t$, substitute
$u=t a(y)$, now with the unscaled $a(y)=\tanh(Ty)/y$.
The integral $mJ(x)$ is the $dy/(2\pi)$ integral of
$$
 W_g(1+iy)e^{im\Im D(1+iy)}
 \left[m\int_0^{x a(y)} f_m(u)e^{-imyu}\,du\right],
 \qquad f_m(u)=e^{-m(u-1-\log u)}/u .
$$
For $x\in[p,1]$ replace the phase by $my$ and the cutoff by $xT$.
The bracket is bounded by $4/|y|$ by unimodality and integration
by parts, since the maximum of $f_m$ is at most $e^{1/m}$.
Also $(\Im D(1+iy))'=\pi y/\sinh(\pi y)$, giving a phase change
before multiplication by $m$ of at most $\pi^2|y|^3/18$.
The cutoff changes by at most $T^3 y^2/3$. The error in the whole
integral is at most
$$
 (4\pi^2/18+2T^3/3)\frac{8}{2\pi}
 \frac{\Gamma(3/2)\Gamma(32-3/2)}{\Gamma(32)}<.07 ,
$$
using $mh^3=8$. Fourier inversion gives the nonnegative expression
$\int_0^{xT} mh f_m(u)g(k+mh(u-1))\,du$, where
$g(v)=v^{63}e^{-v}/63!$ on the positive half-line and zero otherwise.
Indeed $W_g(1+iy)$ is the characteristic function of
$(\mathrm{Gamma}(k,1)-k)/h$. On $-\sqrt{k}\le mh(u-1)\le0$ we
have $f_m\ge e^{-k/(1.98mh^2)}$ and
$g\ge g(k)e^{-1/(2(1-1/\sqrt{k}))}$ by the logarithmic series.
The original $mJ(x/2)$ has cutoff below $T/2$ and absolute value
below $.0001$. Even after both deductions the lower bound is
above $.193$ by the script. Since the dilation integral is
$(ex)^{-m}(J(x)-J(x/2))$, the second estimate follows.

**Saddle.** For the first estimate choose $s\in[0,1]$ with
$m(F_x^0)'(s)=kv/(h(v+h))$ by the real endpoint signs. Thus
$0\le P(s)-x\le2kv/(mh(v+h))$ and
$p-x\le v(v+2kh)$. This saddle includes the end case $v=0$.
Put $d=v+h$, $M=mv+k/d^2$, $\theta=k/(d^2 M)$. After moving to $s$
and setting $y=u/\sqrt M$, divide by
$W_g(s)e^{mF_x^0(s)}/(2\pi\sqrt M)$. The normalized Gaussian
is $e^{-a u^2}$ with $a=m(F_x^0)''(s)/(2M)+\theta/2$.
For $v\le v_0=.00006$ use the segment $|y|\le d$, and otherwise
$|y|\le v_0$. With $J$ a bound on $|(F_x^0)'''|$ and both integrands
bounded by $e^{-c_0 u^2}$, the integrated error on this segment is
at most
$$
 \frac1{c_0^2}\left(\frac{mJ}{6M^{3/2}}
           +\frac{\theta^{3/2}}{3\sqrt k}\right).
$$
Indeed the linear terms cancel, the third logarithmic derivative
of the window is bounded by $2k/d^3$, and one integrates the
straight-line interpolation between the exponents.

For small $v$, $\Re Z'>1.5$ locally, giving a drop at least
$.3vy^2$ by the same derivative estimate. Thus $c_0=.25$ works,
including the window via $\log(1+u)\ge u/2$ for $0\le u\le1$.
At 1, $(F_x^0)''=(p-x)Z''$ and
$(F_x^0)'''=-2T^2/3+(p-x)Z'''$. The local fourth derivative bound
gives $J=2$ and $a\le1.1$. The minimum of
$Mm^{-2/3}=r+64/(2+r)^2$ over $r=m^{1/3}v\ge0$ exceeds 5.
The error is below $1.2$. For the exact tail keep one inverse
power in the window, bounding the others by $2^{-31}$. This costs
at most $\pi 2^{-31}\sqrt{64+q}e^{-q/1000}$ where $q=mv d^2$,
maximized at $q=436$. The Gaussian tail starts at $\sqrt M d\ge8$.
For large $v$, use $J=388$, $a\le220$, $c_0=.1$,
$\theta\le k/(mv^3)$ and $mv^3\ge2.16\cdot10^{11}$.
The error is then below $.014$, and the exact tail is at most
$2\pi\sqrt{2m}\,e^{-mv_0^3/1000}$. In either case the sum of
both tails is below $.001$. The normalized integral is real by
conjugation and exceeds $.1$. Now $W_g(s)\ge1$, $M\le2m$ and
$F_x^0(s)\ge-B(x)$ finish the estimate.
