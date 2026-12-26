# Referee audit of the effective crossing estimates

**Verdict.** I found no gap in [the envelope and one-sided gap](../a15/README.md),
[the saddle lemma](../a15/saddle.md) or [the dilation average](../a15/mellin.md)
through commit `c72b67c`. The bounds hold uniformly for real $m\ge10^{24}$.
The argument needs the unperturbed part of [the strip estimates](../a12/descent.md)
and elementary crossing identities. It gives independent proofs of Propositions
1 and 2 of [Peng–Wu](../../papers/pengwu-sprint.txt) (PW), with quantitative
errors. In particular no asymptotic uniformity as the contour approaches the
turning point is assumed from PW. See [the application audit](application.md)
for use of the envelope in the finite slit theorem.

I checked the analytic arguments below and independently bounded the scalar
inequalities in [check.py](check.py). Run from the repository root with

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 17 venv/bin/python sprint/a25/check.py
```

The checks use exact rational arithmetic, the alternating arctangent series
in Machin's identity, and elementary Taylor majorants. They cover scalar
reductions of the proof. The analytic arguments remain human-reviewed.

## Strip and contour conventions

For PW (2), (3), (6), the positive transforms are holomorphic by local
domination by their values at smaller positive arguments. The real identity
extends with the logarithm real on the positive axis. Normalization gives
$f(a)\le a^{-m}$ and $G(a)=a^{-m}+R(1/a)\le a^{-m}+1$.
All compact energy intervals have finite measure. The gap implies PW (9)
by extracting the decay beyond $1/q$. No attainment of the supremum is needed.

After filling 0 and 1, $Z$ is nonvanishing and holomorphic on $-1<\Re w<2$.
Differentiation gives
$$
 D'(w)=w Z'(w)/Z(w)=1/(1-w)-\pi w/\sin(\pi w).
$$
Power series give $Z(0)=Z'(0)=p$, $Z(1)=Z'(1)=T$, $D'(0)=0$ and $D''(0)=1$.
Reflection gives $Z(1-w)=1/Z(w)$ and then $D(w)-D(1-w)=\log Z(w)$
by differentiation and evaluation at $1/2$. On the right,
$Z(1+iy)=(1+iy)A(y)$, $D'=1+yA'/A-i A'/A$.
Consequently $\Re D=\log A$ there and reflection gives
$\Re D(iy)=-\log(1+y^2)/2$. This checks PW (11)–(17).

On the wider strip $[-.5,1.5]$ in real part the vertical edges give
$|Z|\le3$ and $|D'|\le2+3\pi/2<7$ by $|\cot(Tw)|=1$ and
$|\sin(\pi w)|=\cosh(\pi y)$. The bounds persist by the maximum principle
since $|Z|\to1$, $D'\to0$ uniformly at vertical infinity. Cauchy with radius
$.4$ gives $8,38,300$ for the first three derivatives of $Z$ and $18,88$
for derivatives two and three of $D$. For $F=D-xZ$, $0\le x\le p$,
$|F^{(4)}|\le42/.4^3+72/.4^4<4000$.

The derivative signs follow from the edge formulas in PW §3.2 and
the harmonic minimum principle on truncated strips. On the left one uses
$1+y^2\le\sinh(\pi y)/(\pi y)<(1+y^2)/(1-y^2)$ for $0<y<1$ by
coefficient comparison. For $y\ge1$ only the lower bound is needed.
The real part of $Z'$ is positive throughout and the imaginary part is
positive for $y>0$, using $Z'\to0$ uniformly, conjugation, and the strong
principle. Thus $Z''(s)\ge0$ on $[0,1]$ and $p\le Z'(s)\le T$.
For $|y|\le2$ the vertical edges give $\Re Z'\ge p/25$ and
$\Re Z'\ge T/\cosh^2\pi$, respectively, both above $.01$.
The harmonic barrier in the descent proof has zero horizontal values and is
at most $.01$ on those vertical edges. Its minimum up to height one is at
least $\cos(\pi/4)/(100\cosh(\pi/8))>1/200$.

In particular $\Re Z(s+iy)\ge y\coth(Ty)/(1+y^2)>0$ with the continuous
value at zero. This confirms the branch of $\log Z$ in the crossing
formula for nonintegral $m$. In all uncut contour shifts the Gaussian
window dominates at the horizontal ends for each fixed $m$. The inverse
real part grows at most linearly, $|\Re D(s+iy)-\log A(y)|\le7$, and the
same control applies after reflection. Vertical lines are oriented upward,
with $\int|W(s+iy)|dy/(2\pi)\le e/(2\sqrt\pi)<1$. Each shifted kernel is real
by conjugation.

## Saddle at and below the turning point

For $v=1-s$ one has $P(s)=v\cot(Tv)$, strictly increasing in $s$ up to
$p$, and
$$
 p-P(s)=\frac{\int_0^{Tv} t\sin t\,dt}{T\sin(Tv)}
 \le T^2v^2/3=\chi v^2.
$$
For $w=s+iy$, $y>0$, expand $P(w)=(v-iy)\cot(T(v-iy))$.
In the drop derivative $\Im((P(w)-P(s))Z'(w))$ both terms are nonnegative.
Indeed $\Re P(w)-P(s)$ has the sign of $y\coth(Ty)-P(s)$ and the numerator
of $\Im P(w)$ is $v\sinh(\pi y)-y\sin(\pi v)$. Up to height one
$$
 \Im P(w)\ge vy\,\frac{5y^2+2v^2}{11y^2+5v^2}\ge .4vy.
$$
This uses the cubic term of $\sinh$, the integral of
$1-\cos t\ge 2t^2/\pi^2$ to $\pi v$, and $\cosh\pi<12$.
Hence the derivative is at least $vy/500$ to height one and remains
nonnegative above it. Integration proves (1) of the saddle lemma.
For $y\le.001$, $\Re Z'(s+iy)\ge p-.038>.59$ improves the quadratic
coefficient to $.118v$.

At the chosen line $v=\lambda=\max(1-s_x,m^{-1/3})$, the change
$x-P(s)$ is zero or lies in $[0,\chi\lambda^2]$ with $\lambda\le10^{-8}$.
The drop loses at most $(x-P(s))\min(19y^2,6)$ by Taylor and the global
bound on $Z$. This proves both (3) and (3a). Also $F(s)\ge F(s_x)$
because $F'=(P-x)Z'\le0$ between those abscissae.

Upon scaling $y=hu$, $h=(m\lambda)^{-1/2}$, the phase polynomial is
$-a u^2+i(bu+cu^3)$ with the signs and factors in (4). The window adds
$2ishu-h^2u^2$. Both exponents have real part at most $-.1u^2$ in
$|hu|\le.001$, so the straight-line comparison is valid even for large
phase errors. The integrated error there is bounded by
$$
 m^{-1/3}\big(20+(5+167\cdot75)\sqrt{10\pi}\big)<.0008 .
$$
Here $h,mh^4\le m^{-1/3}$. For $U=.001/h\ge10^5$ the model tail is at most
$10e^{-.1U^2}/U$. For $N=m\lambda\ge10^{16}$ the exact tail is at most
$\sqrt{\pi N}\exp(-10^{-6}N/2000)$, below $.0001$ even using
$e^{-z}\le2/z^2$. Thus the total error is below $.001$.

At $1$ the equalities $P'=0$, $P''=-2T/3$ give
$|F''(1)|\le38\chi\lambda^2$, $|F'''(1)+2\chi|\le300\chi\lambda^2$.
The third derivative bound $388$ gives $a\le(38\chi+388)/2<220$.
For $\lambda\le10^{-5}$ let $E=4000\lambda+300\chi\lambda^2$.
Then $|a-\chi|\le(E+38\chi\lambda)/2$, so $.80\le a\le.85$.
Since $m\lambda^3\ge1$, $0\le c\le(2\chi+E)/6<.29$.
Only $m\lambda^3=1$ permits $b\ne0$, when
$-\chi(T+38\lambda)\le b\le0$. For larger $\lambda$, $b=0$ and
$|c|\le65/\sqrt{m\lambda^3}<.003$. Thus $bc\le0$ in both ranges.
Gaussian moments of orders two and six give the stated factor
$1-b^2/(4a)-15c^2/(16a^3)>.3$. The model integral exceeds $.03$.
Restoring the prefactor gives at least
$(.03-.001)m^{-1/2} e^{-mB(x)}/(2\pi)$, including $x=0,p$.

## Dilation average

### Cubic sine estimate

For a decreasing nonnegative weight the signed integral of $\sin v$
on any interval in $[0,\infty)$ is bounded above by its integral on
the first full positive half-wave. Discard any initial negative piece,
enlarge the first positive piece to its full lobe, and pair each following negative lobe
with the next positive one, possibly truncated. Translation by full
periods only decreases the first-lobe bound. The analogous lower bound
uses the first negative lobe. This also works for the integrable products
with $1/v$ at zero.

For $\delta>0$ the scale $\sqrt{\delta/(3b)}$ gives
$\phi=A(3u-u^3)/2$. At $u\ge\sqrt3$, $v=-\phi$ gives
$u v'=3v+3Au$ increasing. The cost is at most
$\min(\pi/3,2/(3\sqrt3 A))$, using $\sin v/v\le1$ and
$\int_0^\pi\sin v\,dv=2$. For $\delta=0$, $v=by^3$ gives the same
$\pi/3$ bound. For $A\le\pi$ the remaining part has favorable sign.

For $A>\pi$ the interval in $[0,1]$ costs at most
$\log(3/2)+3/(2\pi)<.884$ by the displayed differential identity in
[mellin.md](../a15/mellin.md) and the chord of $1/v$ on $[\pi,2\pi]$.
For $\pi<A\le2\pi$, $3(1.54)-1.54^3<1$, so adding the middle and tail
parts costs at most $\log(1.54)+2/(3\sqrt3\pi)<.56$.
For $A\ge2\pi$, split at $c=1.3$. After $c$, the weight
$2/(3Au(u^2-1))$ decreases. A sine primitive on any interval has
oscillation at most 2, giving the cost through $\sqrt3$.
The total additional cost is at most
$\log c+2/(3\pi c(c^2-1))+1/(3\sqrt3\pi)<.562$.
Thus every subinterval has lower bound $-1.45$, including after multiplying
by a nonnegative unimodal weight of height one, by superlevel integration.

### Normalization and small heights

Use the notation of the dilation lemma locally. On the right $B'=\Re D'=d$
and $B(0)=0$. With $h=t A(y)$, $dt/t=dh/h$, the modulus factor is
$e^{-mI(h)}$ and the phase is $2y+mB-myh$. Conjugate halves of the contour
give precisely $\pi m J/e$ in (3). Absolute integrability follows already
from the Gaussian window and $\int_0^\infty F(h)dh<\infty$.

For $r=v/\sqrt m$, $|v|\le m^{1/12}$ one has $|r|\le m^{-5/12}$ and
$$
 |\log F(1+r)+v^2/2|
 \le\frac{m|r|^3/3+|r|}{1-|r|}<4m^{-1/4}.
$$
The resulting central $L^1$ error is bounded by
$3\cdot4m^{-1/4}/(1-4m^{-1/4})$. Outside this range monotonicity and
$I(1\pm s)\ge s^2/4$ at $s=m^{-5/12}$ give a tail bounded by
$3\sqrt m\,e^{-m^{1/6}/5}<m^{-1/4}$, using $e^{-z}\le7!/z^7$.
This uses $e^{-I(h)}/h=e^{1-h}$ for $h>0$ with zero extension below.
The Gaussian tail is at most $2m^{-1/12}e^{-m^{1/6}/2}\le4m^{-1/4}$.
These bounds prove both parts of (4).

The Jacobian for $(s,v)$ cancels $m$. From $1-y^2\le a(y)\le1$ and
$d(y)\ge1-\pi^2y^2/6$ at small heights (series with geometric majorant),
$|B(y)-y|\le2y^3$. The endpoint shift is at most $2s^2/\sqrt m$,
and the exponential replacement costs after integration at most
$3(L^3/(3m)+(L^2+L^4/2)/\sqrt m)$. At $L=200$ the total cost is bounded
by $20L m^{-1/4}+2(L^3+L^4)/\sqrt m\le.007216$.
The Gaussian Fourier integral through $v=0$ is at least
$\pi/2-4/L^3$ by the Gaussian tail. Since $V\ge0$, pairing half-waves
against $e^{-v^2/2}/v$ gives nonnegative remaining contribution.

### Remaining heights

Both $F,F'$ vanish at zero. Two integrations by parts leave
$iF(H)e^{-imyH}/y$ and an error bounded by
$(|F'(H)|+\int_0^H |F''|)/(my^2)$. The two extrema of $F'$ are the
displayed roots of $F''$ and have magnitude at most
$\sqrt m(1-2/\sqrt m)^{-2}<1.01\sqrt m$.
Variation is bounded by four times this value since both endpoint limits
of $F'$ vanish. Integration costs at most $6/L=.03$.
Taking the real part of the boundary term gives the **positive** sine
of $m(yH-B)-2y$ in (5).

* For $y\ge2$, $H\le1/2$ lies below the mode of $F$, and
  $I(1/2)\ge1/8$ gives cost at most $16/m$. On $[.1,2]$,
  $H\ge a(2)>1/4$, $-yH'/H=1-d\ge y^2/5$.
  Hence $dy/y\le2000|dH|$ and the combined cost is below $.0001$.
* For $Y=m^{-1/4}\le y\le.1$, $d\ge.98$ and
  $1-d\ge\pi^2y^2/(6+\pi^2y^2)\ge1.6y^2$.
  Also $-d'=d(\pi y\coth(\pi y)-1)/y\le4y$ since
  $t\mapsto\sinh(t)/t$ increases. Thus $\theta'=(H-1)d$ and
  $\theta''\le(-.99\cdot1.6\cdot.98+.04)y<-y$.
  For phase $m\theta-2y$ the interval where its derivative has magnitude
  at most $\sqrt{mY}$ has length at most $2/\sqrt{mY}$.
  Each other piece costs at most $2/\sqrt{mY}$ by monotone derivative
  integration by parts. The stated constant 8 is sufficient. Separate
  superlevel integration of the decreasing weight and $F(H)$ works
  because $H$ decreases and $F$ has a single mode, of height at most
  $1+2/m$. This yields $9m^{-1/8}\le.009$.
* On the complex circle $|z|=.5$, $|\sinh(\pi z)|^2\ge4|z|^2$
  by the sine chord and $|\cosh(Tz)|\ge1-\pi^2/32$.
  The series bound for $|\sinh(Tz)/(Tz)|$ is $(1-\pi^2/96)^{-1}$.
  Thus both even functions $a,d$ have modulus below 3.
  Their Taylor remainders after the quadratic term are bounded by
  $48y^4/(1-4y^2)$. Integrating $d$ for $B$ gives the claimed cubic
  with remainder at most $48(T+1/5)y^5/(1-4Y^2)<200y^5$.
  On $[L/\sqrt m,Y]$ the phase and window replacement costs at most
  $2(Y^2/2+2Y+40mY^5)<.0001$, as $mY^5=Y\le10^{-6}$.
  The cubic coefficients satisfy $\delta=m(X-1)\ge0$ and
  $b=m\chi(X-2/3)>0$, so the cost left is at most $1.45(1+2/m)$.

All costs beyond $1.45$ sum to less than $.05$. Hence
$mJ(x)>(\pi/2-1.45-.05)e/\pi>.01$. For $t\le1/2$ one has
$tA(y)\le tT<1$. The modulus bound follows by monotonicity of $I$ there.
Since $I(T/2)\ge(1-T/2)^2/2>.02$, the integral up to $x/2$ is bounded
by $e e^{-(m-1)/50}<.001/m$. This proves both claimed lower bounds.

## Envelope, reconstruction and gap

1. Scale PW crossing at $Z/C$ and divide by $C^m$. On the right the
   constant term costs at most 1 since $\Re D(-iy)\le0$.
   Shift only the term containing $f$ to the left. There its modulus
   apart from the window is bounded by $A^m(CA)^{-m}=C^{-m}$.
   The original right integral is absolutely integrable before exchanging
   $x,w,C$ since $(A/C)^m G(A/C)\le1+T^m$. PW (31) follows by using
   $G(b)$ for $b\le1$ and $e^{-m(b-1)}G(1)$ on the restricted tail
   otherwise. Maximizing $b e^{-bx}$ gives $(ex)^{-1}$. These
   pointwise bounds continue to hold inside the window integrals.
2. Removing $x>1$ leaves an upper bound 4 for each $C$. Under
   $t=x/C$ the dilation measure becomes $-dt/t$ for $x>0$.
   Hence the average on $[p,1]$ is $(ex)^{-m}(J(x)-J(x/2))$.
   On $[0,p)$ each dilated kernel is nonnegative, also at the atom zero.
   Thus $H\le4m\log2/.009<500m$. At $C=1$ the tail above $p$ costs
   at most $H+2$. Positivity through $p$ gives the other term at most
   $1000\sqrt m(4+H)$. The sum is below $m^2$, counting $p$ twice.
3. For the Cauchy formula, $L(u)=W(u)e^{mD(u)}R(1/Z(u))$ exactly.
   Before the pole factor, left, subtracted right, and high right cost
   $1,1,2+H$ respectively by the same pointwise estimates.
   The pole costs at most $m$ on the original lines. Shift the individual
   energies $0\le x<p$ as in PW §6. Clipping still leaves distance
   $\ge1/m$ from $u$ since $1/m\le u\le3/4$, and moves the new line
   at most $1/m$ from $s_x$. Descent and $|D'-xZ'|\le15$ bound each
   shifted term by $m e^{15-mB(x)}$. The right line oriented upward
   gives a positive residue exactly for $s_x<u$. Equality stays to the
   left of the new line and contributes no residue. The piecewise shifts
   are measurable in $x$ and the envelope bounds the integrated error.
   In total $m(4+H)+m^3 e^{15}<m^4$ before division.
4. Put $d=\sqrt{\log(m)/m}\le10^{-11}$. Then $u_0=4d$ is in range,
   $D(u_0)\ge(8-88\cdot64d/6)d^2\ge7d^2$ and
   $Z(u_0)\le p+(4p+304d)d\le p+2.6d$.
   If $q\ge p+4d$ then $qt_0\ge1+2d$, giving $R(t)\le1/m$ for
   $t\ge t_0$ by $I(1+2d)\ge d^2$. For $u\ge u_0$ up to $3/4$
   the previous low-energy partial integral can only decrease.
   The new energies, including any atom at $P(u_0)$ when $u>u_0$,
   obey $B(x)-xZ(u)\le-D(u_0)$ by monotonicity.
   Combining the two reconstruction errors and the envelope costs
   at most $2m^{-3}+m^{-5}<1/m$. Finally
   $t_*=(1+\sqrt2)/3<.81$ and $G$ is decreasing, giving the uniform
   upper bound $.81^m+2/m<1$ for the full supremum, a contradiction.
   For $m\ge10^{100}$ the asserted error below $10^{-48}$ follows
   already from $\log10<3$ and monotonicity of $\log(m)/m$.
