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

## Slit parameters, banks, right and left

Reset the notation to the tilted contour. Define
$$
 A=\cosh(\pi Y_0),\quad c=.318242,\quad Y_0=3.93656,\quad
 b=\pi c/(2A^2),\quad \rho=\sqrt b,\quad \tau=mb^2,
 \quad \alpha=32/(m^{2/3}b),\quad \lambda=3\rho+\alpha,
$$
$$
 \eta=7.25\rho+(4+\tfrac12\log\tau)/\tau,\quad
 q_0=p(1-(1-\eta)b),\quad
 z=w+2b,\quad j=\frac{\sin(\pi w)/A}{1+\sqrt{1-(\sin(\pi w)/A)^2}},
 \quad U=\frac cA j ,
$$
$$
 h=U-\lambda b z-5.1 b^2\frac z{1.7\rho+z},\qquad
 F=D+h,\qquad F_x=F-xZ,\qquad X=F'/Z',\qquad
 W=e^{w^2}\left(\frac b{w+3b}\right)^2 .
$$
Suppose $q\ge q_0$ and use the analytic identity
$$
 H=W e^{m(D(1-w)+h(w))} f(Z(1-w))
 =W\left[e^{mF}G(Z)-e^{m(D(1-w)+h(w))}\right].
$$
The strip is $-2b\le\Re w\le1$ with cuts on $\Re w=1/2$ at
$|\Im w|\ge Y_0$. These are the only cuts of the principal square
root there. The poles of the rational functions are strictly outside.
The principal square root has nonnegative real part, giving $|j|\le1$.
The relation $\sin(\pi w)/A=2j/(1+j^2)$ gives the sign of $\Re U$,
zero on the original two edges and nonpositive on the displaced left.
The real part on either bank at height $Y$ is $c/\cosh(\pi Y)$.
The constant $b$ is about $3.6227520\cdot10^{-11}$, $\tau>1312$,
$\eta<.006$ and $q_0>p(1-b)>.6366197$.

**Both banks.** On $w=1/2+iY$ write $t=e^{-\pi Y}$,
$x=(Y+t/2)/(1-2Yt)$. By direct trigonometry
$|Z|=1$, $(Z-i)^{-1}=x+i/2$, and the packet ratio is $x-1/(4x)$.
The numerator of $x'$ is $1-(\pi/2+2\pi Y^2)t+t^2>0$ for $Y\ge Y_0$.
The ratio starts above $3.87318899$. The normalized operator estimate
therefore gives $|Z-i|^m|f(Z)|\le4$, including the unit diagonal loss.
Conjugation supplies the opposite height and the reflected argument
in $H$.

Differentiating $\Re D(w)+\log |w-1|$ along the midline gives
$2\pi Yt/(1+t^2)$, with the primitive tending to zero at infinity.
Also $|(w-1)(Z-i)|=(1-2Yt)/\sqrt{1+t^2}$. Consequently
$$
 \log|Z-i|-\Re D(w)
 \ge pt-(2Y+p)t^3-t^2/2-2Y^2t^2/(1-2Yt)
 \ge pt-2.05Y^2t^2 .
$$
Dividing the losses by $Y^2t^2$ gives decreasing functions. Multiplying
by $\cosh(\pi Y)$ now gives a lower bound
$1/\pi-1.025Y_0^2 e^{-\pi Y_0}>c$ with slack $>2.76\cdot10^{-7}$.
The rational penalty has nonpositive real part in the whole strip,
while the linear term on a bank is at most $-1.5 b^{3/2}$.
Thus $|H/W|\le 4e^{-1.5m b^{3/2}}$ on each of the four banks.

**Vertical descent and cutoff.** Real differentiation of $U$ bounds
$|h'(s)|\le1.01 b$, with $h'<0$ on $[1/2,1]$. The rational term has
first through third derivative bounds $3\rho b$, $4b$, $7\rho$.
For $|y|\le1$, $|U'''|\le4000b$ by the Cauchy estimate on $U'$
of radius $.1$. Since $\Re U(1+iy)=0$ and the derivative in $y$
vanishes at real points, its effect on the drop derivative is at most
$4000 b v y$ for $y\ge0$. The rational term is favorable. Changing
$x$ from $P(s)$ to $X(s)$ in the drop costs at most $154 b v y$
in the derivative when $s<.5$, by $Z'(s)>.5$, $v>.5$, and
$|Z''|\le38$. When $s\ge.5$ its sign is favorable.
Above height one, the loss $2c/A+6\cdot2.02 b$ is below $1/40000$.
The unperturbed bounds thus give
$$
 F_x(s)-\Re F_x(s+iy)\ge v\min(y^2,1)/2000,
 \qquad \text{and at least } .1v y^2\quad(|y|\le.001).
$$
Only heights up to 3.5 are needed here. In particular
$Z'X'=F_x''(s)>0$ at the saddle for $s<1$.
These estimates hold with the new $\lambda$ even if it is below
the lower limit quoted for the older tilt.

Take $x_*=X(1-.6\rho)$. From
$p-P(1-v)=p\int_0^{Tv} t\sin t\,dt/\sin(Tv)$, the gap lies between
$v^2/3$ and $v^2$, and is at most $.55v^2$ at this cutoff. Since
$Z'(1-v)\ge T-38v$,
$$
 0<p-x_*\le \left(.55\cdot.6^2+
             1.01/(T-38\cdot.6\rho)\right)b<.85 b .
$$
For $x_*\le x\le p$, $B'(x)=Z(P^{-1}(x))$ and $B(p)=1+\log p$
give
$$
 B(x)-1-\log x=\int_x^p\frac{1-P^{-1}(t)}t\,dt
 \le \frac{4\sqrt3}3(.85 b)^{3/2}<2 b^{3/2}.
$$
On the right $\Re h\le-3b^{3/2}-32m^{-2/3}$ since $\Re U=0$.
Applying the gamma envelope with $a^m e^{-max}\le(ex)^{-m}$ for
$x>x_*$ cancels the entire $32m^{1/3}$ cost. The dual tail above
1 costs an additional 2 before the penalty. The subtracted term
is bounded using $\Re D(-iy)\le0$. These pieces and the four banks
together cost at most $.01 b e^{mC}$ after multiplying by $W$ and
integrating in $dy/(2\pi)$, where $C=(-.5-\eta+32000b)b^2$.
Indeed each boundary window integrates absolutely to at most 1,
$C>-b^2$, and $6m^2 e^{-m(b^{3/2}-b^2)}<.01b$ from the lower
dimension endpoint, decreasing thereafter.

**Left.** Put $a_d=\Re Z(1+d+iy)$ and $J_d=\Re D(1+d+iy)-\log a_d$.
At $d=0$ both $J$ and its first normal derivative vanish by
$P(1+iy)=1/a_0$. Its second normal derivative is the Laplacian
$|Z'|^2/a_0^2=u^2/y^2+(1-u)^2$ with
$u=1-\pi y/\sinh(\pi y)\in[0,2y^2/(1+y^2)]$, hence at most 1.
For $0\le d\le2b$ use $a_d>.48$ up to height 2.
Above 2 the tangent formula gives $|Z-i|\le2/y$ on the disk of
radius $.4$ about the point at positive height $y$, and
$a_d\ge.98/y$ by integration from the boundary. Reflection gives
the required positivity of $\Re Z$ on the displaced left as well.
Dividing the first three derivative bounds by $a_d$ gives $17,80,626$
using Cauchy on the disk for large heights. Thus
$|\partial_d^3 J|\le88+626+3\cdot17\cdot80+2\cdot17^3<15000$,
so $J_{2b}\le(2+20000 b)b^2$ uniformly.

For $|y|\ge1.7\rho$ the rational penalty at $-2b+iy$ is at least
$2.55b^2$, sufficient. Below this height $U$ is odd near 0,
$U'(0)=b$ and $|U'''|\le4000 b$. Horizontal integration from $iy$
gives $\Re U(-2b+iy)\le-2b^2+11600b^3$. Also
$|Z''|\le2T^3/3+300(2b+1.7\rho)<2.6$ near the corresponding
right segment. Taylor expansion first on the real axis, then
vertically, gives $q_0 a_{2b}\ge1+\xi-.83 y^2$,
$\xi=(1+\eta-60b)b$. The tangent to $I_+$ at $1+\xi$ gives
$$
 I_+(q_0a_{2b})\ge(.5+\eta-62b)b^2-.87 b y^2 .
$$
Indeed $I_+(1+\xi)\ge(\xi^2-\xi^3)/2$ and the slope is at most
$\xi$. The rational penalty is at least $5.1 b y^2/(2\cdot1.7^2)$.
The total positive error coefficient is at most
$20000+11600+62<32000$, proving $|H/W|\le e^{mC}$.

## Localization and pole

The zero $s_0$ of $X$ lies in $(-1.5b,-.99b)$ by the endpoint
derivative estimates, using $|U''|\le40b$, $|D'''|\le88$,
and $\kappa=6\rho+\alpha<.000237$. For $-2b\le s\le0$,
$$
 F(s)\ge s^2/2+b s-\kappa b(s+2b)-200 b^3
 \ge(-.5-\kappa-\kappa^2/2-200b)b^2 .
$$
Completing the square and using $32200b+\kappa^2/2<.5\rho$ gives
$F(s_0)-C\ge(\eta-6.5\rho-\alpha)b^2$. Curvature on this negative
interval exceeds $.99$. For $u=(s-s_0)/b$ this gives
$$
 e^{m(F(s_0)-F(s))}/W(s)\le(2.01+u)^2e^{-.495\tau u^2}<4.1.
$$
For $s\ge0$ up to the cutoff use monotonicity of $F$ and the
drop to $s_0$ from zero to get $4b^{-2} e^{-.495\cdot.99^2\tau}<1$.

For $x\in[0,x_*]$ put $s=X^{-1}(x)$, $v=1-s$,
$\ell=(mv)^{-1/2}$ and $a=F_x''(s)/(2v)$. By descent $a\ge.1$.
For $s\ge0$, $P'(s)=Tv+(Tv\cot(Tv)-1)\cot(Tv)\le Tv$. Hence
$$
 F_x''(s)=P'(s)Z'(s)+h''(s)-h'(s)Z''(s)/Z'(s)
 \le T^2v+1317b\le2.5v.
$$
For $s<0$, $x\le X(0)\le2.02 b$, so the bound follows from
$D''(0)=1$ and the derivative estimates. On $|y|\le.001$ one has
$|F_x'''|\le400$. For $v\le.0001$, $|y|\le.0002$ the bound is
4 by expanding at 1 as for the gamma saddle, using
$p-x\le.823v^2+2.02 b$ and $|h'''|\le.036+7\rho$.

The original contour for $H$ uses both sides of both cuts. At fixed
height the notches may shrink first because $U$ is bounded even at
the tips. The horizontal closures at infinity vanish by the Gaussian
window and polynomial growth for fixed $m$. In the individual
low-energy kernels move just the middle heights $|y|\le3.5$ to
the saddle abscissa. This crosses no cut. At greater heights
$|\Re D'|\le(1+2b)/y^2+\pi\sqrt{1+y^2}/\sinh(\pi|y|)<.084$
so $\Re F_x<-1.14$ there, whereas $F_x(s)>-1.01$.
The two connectors and outer tails therefore cost at most
$4e^{m(F_x(s)-.13)}$ in absolute values.

Divide the saddle integral by $\ell W(s)e^{mF_x(s)}/(2\pi)$
and put $y=\ell u$. Retain the rational factor
$R(u)=(1+i\ell u/(s+3b))^{-2}$ throughout, with $|R|\le1$.
On $|y|\le.0002$ the difference from $e^{-a u^2}R(u)$ has integral
bounded by
$$
 21\ell+30\ell^2+100J/(6\sqrt{mv^3})<.015 .
$$
This follows by integrating the linear and quadratic log-window
terms and the cubic Taylor remainder against $e^{-.1u^2}$ with
$J=4,400$ as above. The smallest $v$ is $.6\rho$. The omitted
pieces, including the Gaussian tail, cost below $.001$ by the
script's explicit bounds. Since $\ell^2/(s+3b)^2<.002$,
$\Re(1+it)^{-2}\ge1-3t^2$ gives a real Gaussian integral at
least $.97\sqrt{\pi/1.25}$. Therefore the original right-edge kernel
is at least $.24\ell W(s)e^{mF_x(s)}$ by conjugation and restoration
of $2\pi$.

On the displaced left,
$\int |W|\,dy/(2\pi)\le e^{4b^2} b/2<.51 b$.
Combining the contour identity, absolute estimates and the positive
kernel yields
$$
 \int_{[0,x_*]} \ell W(s)e^{mF_x(s)}\,d\nu(x)
 \le 2.2 b e^{mC},
$$
using $.52/.24<2.2$. Absolute Fubini holds on the right before
moving any contours by the bounds on $G(a)$ and $a^m$.
A pole at $u\in[-b,3/4]$ costs at most $1/b$ in all the original
absolute boundary estimates.

For each remaining kernel, shift to $s$ unless $|s-u|<\delta$,
where $\delta=.5/\sqrt m<.024 b$. In that case shift to $s-\delta$
if $s<u$ and $s+\delta$ otherwise. Both choices remain inside the
strip, their distance to the pole is at least $\delta$, and the
pole is crossed precisely when $s<u$. In the displaced case $v>.24$.
On the short horizontals $|y|\le.001$, Taylor expansion and real
symmetry at the saddle bound $|\Re F_x'(s+iy)|\le200y^2$,
while $|F_x''|<3$ by the third derivative bound. Thus the loss in
the exponent per $m$ is at most $200\delta y^2+1.5\delta^2$,
leaving a $.09vy^2$ drop at cost $.375$ in the full exponent.
The shifted window ratio is at most
$e^{2\delta+\delta^2}(1-\delta/(1.5b))^{-2}e^{-y^2}$.
For $.001\le|y|\le3.5$ the loss $16\delta$ leaves
$10^{-10} v$ by the uniform $|F_x'|$ bound (for $U'$ take radius
$.1$ below the cuts). Including connectors and tails, the shifted
integral is bounded by $3.1\sqrt m\,\ell W(s)e^{mF_x(s)}$.
The choice of displacement is measurable. For a residue,
$-xZ(u)\le F_x(s)-F(s)$ since $s<u$ and $Z$ is increasing.

After division by $W(u)e^{mF(u)}$, the residue and shifted terms
together with the absolute boundary contributions give
$$
 R_{\rm primal}(1/Z(u))\le
 4.1\left(2.2(3.1+1.01)+\tau^{-1/2}\right)
 \sqrt\tau\,e^{m(C-F(s_0))}\le38e^{-4+.31}<.95 .
$$
Here $\ell^{-1}\le1.01\sqrt m$. In the exponent the remaining
quantity $(\alpha-.75\rho)\tau=32z-.75z^3/\rho$ at $z=m^{1/3}b$
is bounded by its maximum $\frac{64}3\sqrt{32\rho/2.25}<.31$.
Below $t_2=1/Z(3/4)<.81$ use monotonicity of $G$ to get
$R_{\rm primal}(t)\le t_2^m+R_{\rm primal}(t_2)<1$.
Above $t_1=1/Z(-b)=Z(1+b)$ the real gap bound is strictly below 1
uniformly since $q_0 t_1\ge1+\eta b-14b^2>1$. The three pieces
contradict the normalized maximum.

## Direct passage to unrestricted density

Undo the dilation and take absolute values of arbitrary weights to
obtain the claimed real off-diagonal operator estimate with
$C_0=m q_0/(\pi r^2)$ and right side $(C_0/t)^m\|u\|_2^2$.
A singleton is immediate. One can pass from this finite estimate to
arbitrary packings without periodization. Fix $n,t$ and take $k$ centers
in a ball of radius $L$. Put $h(x)=\sum_i K_{2t}(x-X_i)$.
Completing the square and applying Cauchy–Schwarz on the enlarged
concentric ball give
$$
 k\big(1+(C_0/t)^m\big)
 \ge \sum_{i,j}K_t(X_i-X_j)
 =(4t)^m\int h^2
 \ge \frac{(4t)^m k^2}{\operatorname{vol}(B_{L+\sqrt L})}
          \left(\int_{B_{\sqrt L}}K_{2t}\right)^2 .
$$
As $L\to\infty$, the integral tends to $(2t)^{-m}$, and the ratio
of ball volumes tends to 1. This bounds upper center density by
$t^m+C_0^m$ uniformly in translations. Let $t\downarrow0$ and use
radius $L+r/2$ for the centers of balls meeting radius $L$.
Multiplication by the volume of a radius-$r/2$ ball yields
$$
 \Delta_n\le\frac{(m q_0/4)^m}{\Gamma(1+m)}\le(e q_0/4)^m .
$$
For the last inequality the defining gamma integral restricted to
$[m,m+2]$ already gives $2(m/e)^m e^{-2/m}$.

The extra bits per dimension are at least $(1-\eta)b/(2\log 2)$.
The function $(4+\log(\tau)/2)/\tau$ decreases in this range. Thus
the endpoint checks certify the following downward-rounded additions
to $\tfrac12\log_2(2\pi/e)$.

| Range | Addition in units $10^{-11}$ |
|---|---:|
| $n\ge2\cdot10^{24}$ | 2.59803659 |
| $n\ge10^{27}$ | 2.61310653 |
| $\liminf_{n\to\infty}$ | 2.61314913 |

The script also checks the substitution arithmetic for the earlier
polynomial-envelope formulas at both slit heights. The analytic
route audited here uses the gamma envelope throughout.
