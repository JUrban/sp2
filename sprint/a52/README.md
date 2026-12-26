# Audit of the polynomial envelope and low slit

I found no gap in [the polynomial envelope](../a43/polynomial.md) at `8b420dd` or [the elementary low slit estimates](../a41/slit.md) at `28c54b3`, including the extended rational terms. The envelope holds for real $m\ge10^{14}$. Keeping numerical margins from the proof gives the stronger upper bound $1800m^{3/2}$ for the same sum of two integrals. The slit estimates assume the stated packet input. They leave the displaced left edge, minimum, cutoff and reconstruction to the application. This audit concerns the elementary square-root tilt, excluding the separate optimal-profile construction.

The original checks in a12, a14, a15, a41 and a43 passed. For an independent scalar replay run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 16 venv/bin/python -B sprint/a52/envelope.py
taskset -c 16 venv/bin/python -B sprint/a52/slit.py
```

[The evaluator](enclose.py) uses integers in units of $10^{-40}$ with outward division, interval multiplication and integer square roots. It bounds $\pi$ by Machin's formula and alternating series. For $0\le x\le16$ the exponential Taylor tail beyond degree 160 is smaller than the term of degree 160, by geometric comparison. Negative arguments use reciprocals. The logarithm uses $2\operatorname{atanh}((x-1)/(x+1))$ with an explicit tail bound. These checks cover arithmetic. The analytic review below covers the reductions to scalar inequalities.

## Crossing and unperturbed strip

I checked [PW](../../papers/pengwu-sprint.txt) (2), (3), (6), (11)–(27), (31)–(35) against [a15](../a15/README.md) and [the strip bounds](../a12/descent.md). In particular $D'=w Z'/Z=1/(1-w)-\pi w/\sin(\pi w)$, and reflection gives $D(w)-D(1-w)=\log Z(w)$ by differentiation and evaluation at $1/2$. The transforms on the right half-plane are holomorphic by local absolute domination. The powers with real $m$ use the branch real on the positive axis. On $\Re w=1$, $Z=(1+iy)A(y)$ and $D'=1+yA'/A-iA'/A$ give $\Re D=\log A$, with $A=\tanh(Ty)/y$. Reflection gives $\Re D(iy)=-\frac12\log(1+y^2)$.

The boundary formulas imply $\Re Z'>0$ throughout the strip and $\Im Z'>0$ for $y>0$ by harmonic comparison and uniform decay of $Z'$ at infinity. On the left this follows from $1+y^2\le\sinh(\pi y)/(\pi y)$, with upper bound $(1+y^2)/(1-y^2)$ for $0<y<1$ by coefficient comparison. In particular $Z''(s)\ge0$ on $[0,1]$, so $p\le Z'(s)\le T$. On $-1/2\le\Re w\le3/2$ the vertical edges and uniform vertical limits give $|Z|\le3$ and $|D'|\le7$. Cauchy at radius $.4$ then gives all the quoted derivative bounds, including
$$
 |(D-xZ)^{(4)}|\le 42/.4^3 + 72p/.4^4<2500 \qquad(0\le x\le p).
$$
For each fixed $m$ the Gaussian window absorbs polynomial growth at both ends of all uncut shifted lines, since $\Re Z(s+iy)\ge y\coth(Ty)/(1+y^2)$ and $|D'|\le7$.

## Polynomial envelope

### Saddle

The local estimate of [a43/gamma](../a43/gamma.md#a-uniform-local-drop) applies to $D-P(s)Z$. With $t=\pi(1-s)$ and $u=\pi y$ its quotient for $\Im P$ has numerator at least $(1-\cos t)/3+u^2/6$ and denominator at most $1-\cos t+.51u^2$ up to $y=.01$. The trigonometric part follows by differentiating $t(2+\cos t)-3\sin t$ three times. Thus $\Im P\ge (1-s)y$, and reality of $Z''(s)$ gives $\Re Z'\ge p-150y^2>.62$. The other term of the drop derivative is nonnegative by PW §4.1.

At $s=1-\lambda$, replacing $P(s)$ by $x$ costs at most $19\sigma\lambda y^2$ by Taylor since a nonzero change requires $\lambda=\sigma=m^{-1/3}$ and $x-P(s)\le\chi\lambda^2$ by the sine chord bound. For $y\ge.01$ in that case, $\cosh(\pi y)-1\ge1-\cos(\pi\lambda)$, so the real-part increase of $P$ is at least $(y\coth(Ty)-p)/2>\sigma^2$. Thus the full drop stays above $.3\lambda\min(y^2,.01^2)$. The real saddle value is preserved as a lower bound since $F'\le0$ on $[s,s_x]$.

With $h=(m\lambda)^{-1/2}$ the scaled exponents differ by at most $2h|u|+h^2u^2+2500mh^4u^4/24$ on the local segment. Both real parts are at most $-.3u^2$, justifying straight-line comparison. The error integral is below $.06128$ by Gaussian moments and $h,mh^4\le\sigma$. For the exact and model tails one can replace $e^{-z}$ by $6/z^3$ with $z=.3(.01/\sigma)^2$. Even after multiplication by $\sqrt{\pi m}$ the resulting bound decreases from below $.001$.

The signs in [a15/saddle (4)](../a15/saddle.md) follow from $i^3=-i$. We have
$$
 F'''(1)=-2\chi+(p-x)Z'''(1),\qquad
 |F''(1)|\le38\lambda^2.
$$
For $\lambda\le.00005$, integration of the third derivative gives $a\ge.75$, $|b|\le1.3$, $0\le c\le.3$, $b\le0$. For larger $\lambda$, $b=0$ and the quoted upper bound on $|c|$ decreases with $\lambda$. Dropping the mixed term in the integrated cosine error is valid since $bc\le0$. The Gaussian sixth moment is $15/(8a^3)$ times its mass. The common upper bound on $a$ uses $P'\le T\lambda$ and $Z'\le T$. This gives
$$
 K_m(x)\ge \frac{.23\sqrt{\pi/1.24}-.072}{2\pi\sqrt m}e^{-mB(x)}
 >.0468m^{-1/2} e^{-mB(x)}
$$
including both $0$ and $p$.

### Dilation

With [a15/mellin](../a15/mellin.md) notation, substitution $h=tA(y)$ gives $dt/t=dh/h$, modulus $e^{-mI(h)}$ and phase $2y+mB(y)-myh$. The window and the conjugate negative half produce the normalization $\pi m J/e$. Absolute convergence follows from $F(h)=e^{-mI(h)}/h\le e^{1-h}$. The cubic sine bound concerns arbitrary subintervals. A decreasing nonnegative weight allows enlarging a first positive lobe and pairing each following negative lobe with the next positive one, also when the final lobe is truncated. The first negative lobe gives the corresponding lower bound. On $[0,1]$ in the scaled coordinate the change to $\phi$ costs $\log(3/2)$ plus the integral of $|\sin v|/v$ on $[\pi,2\pi]$, bounded by $3/(2\pi)$ by the chord. Beyond $u=1.3$ for $A\ge2\pi$, the sine primitive oscillates by at most 2 even across $\phi=0$. Thus the whole cost there is at most twice the initial weight. The two other splits pass the endpoint checks in [envelope.py](envelope.py), so the total cost is below $1.4$. Superlevel integration is valid for each unimodal weight.

For $|t|\le1/2$, integration of $I'(1+t)=t/(1+t)$ gives $I(1+t)\ge t^2/3$. Thus with $v=t\sqrt m$ the log-series estimate contributes at most
$$
 m^{-1/2}\int_{\mathbb R}\left(4|v|+4|v|^3/3\right)e^{-v^2/3}\,dv=24/\sqrt m.
$$
The tails cost below $1/\sqrt m$ by $I\ge1/12$ on the remaining positive $h$ range and the Gaussian tail. Hence $\int F\le3/\sqrt m$. For $s=y\sqrt m$, the scaled Jacobian cancels $m$. Replacing the cutoff by $V=(X-1)\sqrt m$ costs at most $1.3s^2/\sqrt m$ pointwise. After this change the Gaussian Fourier integral through $V$ costs at most $2/s$ by parts, since the total variation through $V\ge0$ plus the endpoint is exactly 2. Also $d(y)\ge1-\pi^2 y^2/6$ by the geometric series majorant for $\sinh(\pi y)/(\pi y)$ here. Thus $|B-y|\le\pi^2y^3/18$. The combined error up to $L=60$ is below $.018$. The remaining integral up to $v=0$ is at least $\pi/2-.0001$ by the Gaussian transform. The part from zero to $V$ is nonnegative by half-wave pairing.

After two integrations by parts in $h$, the boundary term is $iF(H)e^{-imyH}/y$, so the real integral indeed has the positive sine of $m(yH-B)-2y$. Since $F'(\infty)=0$, the cost $|F'(H)|$ is covered by the unused variation from $H$ to infinity. The two extrema of $F'$ have modulus at most $\sqrt m(1-2/\sqrt m)^{-2}$. The remainder therefore costs at most $4.04/L$.

* On $[.1,2]$, $-yH'/H\ge y^2/5$ and $H>1/4$ give $dy/y\le2000|dH|$. Above 2 the weight $F(H)$ is at most $2e^{-mI(1/2)}$.
* On $[Y,.1]$, $Y=2m^{-1/4}$, differentiating gives $\theta'=(H-1)d$. The estimates $-d'\le4y$, $1-d\ge1.6y^2$, $H\ge1-y^2$, $d\ge.98$ give $\theta''\le-y$. The interval of small phase derivative has length at most $2/\sqrt{mY}$, and the two monotone outer derivatives cost the same each by parts. Intersecting superlevel intervals for $F(H)$ and $e^{-y^2}/y$ gives cost $6(1+2/m)/\sqrt{mY^3}<.039$.
* On $[L/\sqrt m,Y]$, $|a|,|d|<3$ on the complex circle of radius $1/2$, using $|\sinh(\pi z)|\ge2|z|$ by the sine chord and $|\cosh(Tz)|\ge1-T^2/8$. Series division gives quartic coefficients $2T^4/15$ and $7\pi^4/360$, and Cauchy gives the remaining tails $192 y^6/(1-4y^2)$. Integrating $d$ to get $B$ yields the claimed phase error $2y^5$. Since $mY^5=32m^{-1/4}$, all costs decrease from the checked endpoint. The remaining cubic has nonnegative linear coefficient and strictly negative cubic coefficient.

Consequently $mJ(x)>.03348$. At the lower cutoff $m|J(x/2)|\le em e^{-(m-1)I(T/2)}<10^{-6}$ by $I(T/2)>.02$. All large exponential tails in the replay use $e^{-z}\le j!/z^j$ with $j=1,2,3$, giving decreasing power bounds in this range.

### Assembly

PW (32) divided by $C^m$ costs at most $1+C^{-m}$ after shifting only the $f$ term. Absolute Fubini with $1\le C\le2$ follows from $(A/C)^m G(A/C)\le 1+T^m$. PW (31) applies before integration against the window, of total absolute mass at most one. Removing $x>1$ therefore leaves an upper bound 4 for each $C$. Average with $dC/C$. For $x<p$ the saddle bound gives positivity, including at the atom zero. For $p\le x\le1$ the integral is $(ex)^{-m}(J(x)-J(x/2))$. Hence
$$
 H\le4m\log(2)/.03347<83m,\qquad
 \int_{[0,p]}e^{-mB(x)}\,d\nu(x)+H
 \le \sqrt m(4+83m)/.0468+83m<1800m^{3/2}.
$$
The second step uses PW (34) at $C=1$ above $p$ and the saddle below and including $p$. This counts any atom at $p$ twice, as required.

## Elementary low slit

### Midline and banks

Put $u=-1/2+iY$, $w=1+u$, $t=e^{-\pi Y}$. Then $Z(w)=(1+1/u)\tan(Tu)$ and $\tan(Tu)=i(1+it)/(1-it)$. Direct substitution gives
$$
 \frac1{Z(w)-i}=\frac{Y+t/2}{1-2Yt}+i/2,
 \qquad |u(Z(w)-i)|=\frac{1-2Yt}{\sqrt{1+t^2}} .
$$
Reflection gives $|Z(w)|=1$. The ratio of imaginary and real parts is $x_Y-1/(4x_Y)$ with $x_Y=(Y+t/2)/(1-2Yt)$. Differentiation gives $(1-2Yt)^2 x_Y'=1+t^2-\pi(2Y^2+1/2)t>0$ since $Y^j t$ decreases for $j=0,1,2$ starting at 2.

As $D'(w)+1/u=\pi(1+u)/\sin(\pi u)$, the derivative of $\Re D(w)+\log |u|$ is $2\pi Yt/(1+t^2)$. Its limit is zero by the right-edge identity and uniform decay of $D'$. This checks the sign of the [slit integral](../a14/slit.md#the-unit-circle). For $j=1,3,5$ the integral of $2\pi v e^{-j\pi v}$ from $Y$ to infinity is $2(Y+1/(j\pi))t^j/j$. The alternating bounds on $1/(1+e^{-2\pi v})$ now give exactly $C_-$ and the stated upper error after multiplication by $(1+t^2)/(2t)$. The logarithmic lower bound in a41 gives $C\ge1/\pi-1.08Y^2 t$ since the bracket before multiplication by $1+t^2$ is already positive. Differentiating the integral gives
$$
 (1-2Yt) C'=\pi (1-2Yt)\frac{1-t^2}{1+t^2} C -1-t^2+\pi(2Y^2+1/2)t .
$$
The multiplier of $\pi C$ lies in $[1-2Yt-2t^2,1]$. Applying its lower bound to the constant and its upper bound to the negative term gives exactly the announced positive lower bound. Also $C\to1/\pi$ by the same expansion. [The independent table check](slit.py) reads all 13 rows from the proof. The narrowest coefficient margin is larger than $65\cdot10^{-12}$, at $Y_0=2.23694$.

The square-root cut is reached only at the two indicated rays. Writing $R$ for the principal root, the squared modulus of $AU/c$ is $|1-R|/|1+R|\le1$. On either bank rationalization gives $\Re U=c/\cosh(\pi Y)$. For the upper slit, $1-w=\overline w$, so $\Re D(1-w)=\Re D(w)$ and $|f(Z(1-w))|=|f(Z(w))|$. The lower slit follows by conjugation. Thus the packet bound and $c\le C(Y_0)$ suffice on all four banks, and the linear term contributes $-\lambda b(1/2+d)$. The rational term always has nonpositive real part in the strip.

### Central part and tails

Disks of radius $.05$ centered at heights up to $1.9$ stay clear of both cuts for the bound on $U'$. The rational term is differentiated directly, so this radius places no restriction on its pole outside the strip. On the real line $D$ has minimum zero at zero by $D'=PZ'$, and $D-pZ$ decreases to $\log T-1$. The real $U$ is nonnegative on $[0,1]$ and at least $-2b^2$ on the short displaced segment by the derivative bound. This proves the claimed affine lower bound for $F_x(s)$.

Above height $1.9$, horizontal integration from the right discards the favorable term $\Re(1/(1-w))\ge0$ in $D'$. The upper bound for $\Re F$ decreases, since $y/(1+y^2)<\pi\coth(\pi y)$. It is below $-.60615$ at $1.9$ and below $-.77212$ at $2.2$. In the first range the left-edge value of $\Re Z$ loses at most $8d$ on the displaced segment. At greater heights the explicit formula for $\Re Z(-a+iy)$ follows by multiplying $(-a(1+a)-y^2+iy)/((1+a)^2+y^2)$ by the cotangent. Both terms in the real numerator are positive or zero, with strict positivity of the sum there. Checking $x=0,p$ suffices for the $.2$ tail margin by affinity.

### Descent and curvature

In the unperturbed derivative, $\Im P\ge.4vy$ through height 1 follows from the numerator bound $vy(5y^2+2v^2)$ and denominator bound $11y^2+5v^2$. The barrier in a41 is harmonic, dominated by $\Re Z'$ on both vertical edges and zero on the horizontal ones. After scaling the integration variable by the height, $\cos(\pi y u/2)\ge\cos(\pi u/2)$ for $0\le u,y\le1$. This gives coefficient $.4\cdot.159(p-p^2)/\cosh(\pi/4)>.01110$. For $s<0$, comparison with zero costs at most $(88+2\cdot38)d y$ in the derivative by integrating $D'''$ on the short rectangle and using $|P(s)|\le2d$. Above height one the loss is at most $(2\cdot7+4\cdot3)d$ in the drop.

At $s=1$, $y=1$ the unperturbed drop is $-\log r-1+r\ge(1-r)^2/2>1/18$ with $r=p\tanh T$. In comparing $s=1-v$ with that endpoint, $D(s)-s-D(1)+1\ge0$ follows from $PZ'\le1$. The energy change costs at most $(p-P(s))\Re Z(1+i)\le v^2$, and the remaining real integral has nonnegative real-real product because $\Re P(r+i)\ge P(r)\ge P(s)$ for $s\le r\le1$. Its imaginary product costs at most $2v^2$ by $\Im P(r+i)\le2(1-r)$ and $|Z'(r+i)|\le\coth T+\sqrt2 T/\sinh^2 T<2$. Thus the $1/18-3v^2$ estimate holds when used.

For the rational term $-K b^2 z/(u\rho+z)$ its $j$th derivative has modulus $j!K b^2 u\rho/|u\rho+z|^{j+1}$ for $j\ge1$. Using $|u\rho+z|\ge u\rho$ gives the three stated general bounds under $6K/u^3\le45000$. For $s\ge1/2$ use $|u\rho+z|\ge1/2$ instead. For $K=5.1,u=1.7$ the first coefficient is exactly 3. The derivative of the rational term on the real axis is nonpositive, and its real part decreases along each vertical for $y\ge0$. Since $U'$ has the sign of $\cos(\pi s)$, bounding the opposing signs separately to the left of $1/2$ gives $|h'|\le1.01 b$ even for the wider parameter range.

The formula $U'=2b\cos(\pi w)/(R(1+R))$ and $\Re R>.977$ up to height $1.5$ give the claimed derivative bounds by Cauchy. Integrating horizontally from $\Re U(1+iy)=0$ yields the extra factor $v$ for the real second vertical derivative. Integrating twice in $y$ therefore costs at most $250bv y^2$. The energy change is $-h'(s)V_s(y)/Z'(s)$, favorable for $s\ge1/2$ and otherwise costing at most $2\cdot1.01\cdot19\cdot2 bv y^2$. The combined $327bv y^2$ bound leaves both required margins for $v\ge10^{-4}$. For smaller $v$, $V_1'(y)\ge 5y/13$ follows from the cubic term of $\sinh(\pi y)$ and $1+\cosh\pi<13$. The rectangle estimate loses at most $300vy$, giving $V_s(y)\ge.15y^2$. Since $-h'(s)\ge.9b$ there the extra drop exceeds $.05by^2$ for $0<y\le1$. Above height one the combined perturbation loss is below $.0013$, absorbed by $.011v$ for $v\ge.13$ and by $.0048$ for smaller $v$, with the stated margins.

The curvature identity follows by differentiating $F'=XZ'$ on the real line. Its positivity gives $X(s)\le X(1)\le p$. For $s\ge1/2$ the error above $TP'$ is at most $(10+38\cdot2.02)b<87b$. With $a=Tv\le.02T$, the inequalities $\sin t\ge.99t$ on $[0,a]$, $\sin a\le a$ and $\cos a\ge.99$ imply $P'\le.7a$. For larger $v$ one has $P'\le a$. For $0\le s\le1/2$ in the extended range, the error is at most $2083b<(2.5-T^2)/2$. For $s<0$ and $x\ge0$, $x\le2.02b$ and $D''(s)\le1+176b$. These verify the curvature upper bounds for $v\ge.6\rho$. The general third derivative costs less than $398.237$ for $0\le x\le p$. Close to the right endpoint, the bound 4 follows directly by Taylor from $1$ over distance below $.00023$, using the improved right-half rational derivative bound.
