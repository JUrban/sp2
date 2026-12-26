# Slit contour and finite gains

The strongest finite result in this directory is [the Laguerre packet with the full slit slope](sharp.md). It uses the packet estimate of [Astra 42](../a42/laguerre.md), the Poisson estimate of [Astra 41](../a41/optimal.md), and the [finite contour proof](../a15/slit.md). It gives an added $1.2112\cdot10^{-6}$ bits per dimension above $\frac12\log_2(2\pi/e)$ for unrestricted packings in all dimensions $n\ge2\cdot10^{24}$.

| Note | Role |
|---|---|
| [Slit](slit.md) | Square-root tilt and reconstruction with two branch cuts |
| [Optimality](optimal.md) | Largest derivative for fixed strip, cuts and bank data |
| [Lowered slit](low.md) | Finite contour through height $2.49545$ |
| [Laguerre](laguerre.md) | Elementary transfer through $2.22379$ and classical-only alternative |
| [Sharp](sharp.md) | Full bank slope, revised left penalty and high-energy cutoff |
| [Detour](bend.md) | A change of domain using off-circle packets for the earlier height $3.93656$ |

The five-point packet variants [duplicate](duplicate.md), [refinement](refine.md), [correlation](correlate.md) and [one row](one_row.md) give weaker results independently of the Laguerre approach. The early Poisson tilt below and [its packing conversion](packing.md) were superseded by the slit method.

For the strongest result the following commands replay the scalar estimates from the repository root. The analytic proofs are in the linked notes. These checks use directed arithmetic and do not constitute a formal proof.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for proof in a12/check a15/check a26/check a26/three a33/shear a38/check a41/check a41/optimal a42/check a14/low a14/laguerre a14/sharp
do
    taskset -c 10 venv/bin/python -B "sprint/$proof.py" || exit 1
done
~~~

# Poisson tilt with linear savings

We use the crossing pair, $D,Z,P,p=2/\pi,T=\pi/2$, and the normalization $\sup R=1$ of [Peng–Wu, §§1–4](../../papers/pengwu-sprint.txt). Thus $R(t)=t^m f(t)=G(1/t)-t^m$, $f,G$ are Laplace transforms of positive measures $\mu,\nu$ with kernel $e^{-mtx}$, and $\mu$ has gap $q$. We use their dual envelope (30) and high-energy bound (31). Our argument adapts the shifted contour of [Tanaka, §4](../../papers/tanaka-sprint.txt). We prescribe Poisson data directly on the displaced edge, and use reconstruction on a real interval extending past $T$.

## Conversion theorem

Let $A$ be even, piecewise continuous, $0\le A\le10^{-6}$ supported in $4\le |y|\le20$. Choose
$$
0<b\le10^{-16},\qquad b\le B:=\frac\pi2\int_{\mathbb R}\frac{A(y)}{\cosh(\pi y)-1}\,dy,\qquad d=2b.
$$
Assume that along a sequence $m\to\infty$ the normalized crossing pairs satisfy
$$
 (\Re z)^m |f(z)|\le\exp(-mA(y)+o(m)),
 \qquad z=Z(1+d-iy),
$$
uniformly on the support of $A$. Then eventually
$$
 q<p(1-.99 b).
$$
All $o(m)$ terms here may depend on fixed $A,b$. No density or spacing assumptions on $\nu$ are used.

For packings, this gives a gain of $.99 b/(2\log 2)$ bits per dimension whenever the arc estimate holds for normalized periodic pairs with $q\ge p(1-.99 b)$. Indeed the normalized zero atom is at most 1, and scaling preserves the product of the gap with its $1/m$ power. Apply the density formula and approximation in Peng–Wu §8.

## Geometry and uniform estimates

Set $a_t(y)=\Re Z(1+t+iy)$, $J_t(y)=\Re D(1+t+iy)-\log a_t(y)$. As in Peng–Wu §13.1,
$J_0=\partial_t J_0=0$ identically and $J_t(0)=D(-t)$ with $D(0)=D'(0)=0$, $D''(0)=1$. On $-.1\le\Re w\le1.1$, we use
$$
 |Z|\le3,\quad |Z'|\le8,\quad |Z''|\le38,\quad |Z'''|\le300,
 \quad |D'|\le7,\quad |D''|\le18,\quad |D'''|\le88
$$
from [Astra 12](../a12/descent.md), which derives them by the maximum principle and Cauchy estimates. On $0\le t\le d$, $a_t\ge.48$ for $|y|\le2$, since $a_0\ge\tanh(\pi)/2$. For $y\ge2$, write $u=t+iy$. The identity $Z(1+u)=(1+1/u)\tan(Tu)$ gives
$$
 |Z'|\le 2/y^2,\quad |Z''|\le 4/y^3,\quad a_t\ge .98/y .
$$
Indeed $|\tan(Tu)|\le1.004$ and its first two derivatives are bounded by $7e^{-\pi y},23e^{-\pi y}$ by the exponential formula. This proves positivity on $-d\le\Re w\le1+d$ by reflection $Z(1-w)=1/Z(w)$ and the unperturbed signs. It also gives polynomial growth of inverse real parts there, using the same formula uniformly at infinity.

Consequently $|\partial_t^2 J_t|\le400$ by the bounds on $D'',Z',Z''$, and $|J_d|\le800 b^2$. For $|y|\le\sqrt b$ we have $a_t>1$ and $|Z'|<2$. Thus each partial derivative of $\partial_t^2 J_t$ has magnitude at most $88+300+3\cdot38\cdot2+2\cdot2^3<700$. Since $\partial_t^2 J_0(0)=1$,
$$
 J_d(y)\le2.00003 b^2\qquad(|y|\le\sqrt b).
$$

## Tilt prescribed on the displaced edge

Put $L=1+d$, $z=w+d$. Choose $g$ a constant multiple of $A$, $0\le g\le A$, such that
$$
 U(w)=\frac1{2L}\int_{\mathbb R}g(t)\cot\left(\frac\pi{2L}(z-it)\right)dt,
 \qquad U'(-d)=\frac\pi{4L^2}\int_{\mathbb R}
 \frac{g(t)}{\sinh^2(\pi t/(2L))}\,dt=b.
$$
This is possible since $\sinh(x)/x$ increases on $x>0$, so $A$ in place of $g$ gives at least $B$. The function is real on the real axis and $U(-d)=0$. As in Peng–Wu §12, its real part is the Poisson extension with left datum $g$ and right datum 0. In particular
$$
 0\le\Re U(w)\le10^{-6}(1-\Re w)/L\qquad(-d<\Re w\le1).
$$
Boundary limits on the left hold at continuity points. For contour estimates we can take the limit from the interior for each fixed $m$ by Gaussian domination. The analytic function itself has a limit at each point inside a smooth piece for the smooth profiles used below. More generally one needs only convergence of the upper bounds on absolute values, by dominated convergence applied to $\exp(m\Re U)$.

On the real segment $[-d,1]$ one has $|U'|\le b$ by $|\sin(X+iY)|\ge|\sinh Y|$. On $|\Im w|\le1$, $|U''|\le100 b$ since the majorant for the differentiated cosecant squared acquires factors at most $\pi\cdot1.001$ from the cotangent and $24$ from the shift in height. Indeed for $|t|\ge4$ the ratio $\sinh^2(\pi t/(2L))/\sinh^2(\pi(|t|-1)/(2L))$ is at most $e^\pi/(1-e^{-3\pi/L})^2$.

Use the phase $F=D+h$ with
$$
 h(w)=U(w)-.001 b z-10^4 b^2\frac{z}{\sqrt b+z}.
$$
The last term penalizes heights of order $\sqrt b$ and larger at a derivative cost at most $10^4 b^{3/2}\le .0001 b$. We have
$$
 |h'(s)|\le2b\quad(-d\le s\le1),\qquad
 |h''(w)|\le20100 b\quad(|\Im w|\le1,\ -d\le\Re w\le1),
$$
and $h'(s)\ge.9987 b$ on $[-d,0]$. On the right $\Re h\le-.001 b$, while on the left its real part is
$$
 g(y)-10^4 b^2\frac{y^2}{b+y^2}.
$$

## Upper bound for the primal contour

Assume $q\ge q_0=p(1-.99 b)$. The real gap bound is
$a^m |f(a+ic)|\le\exp[-mI_+(q_0a)]$ by Peng–Wu (9), where $I_+(v)=v-1-\log v$ for $v>1$ and zero otherwise. For $|y|\le\sqrt b$ we have
$$
 q_0 a_d(y)\ge1+1.009 b-13 y^2,\qquad
 I_+(q_0 a_d(y))\ge .508 b^2-14 b y^2 .
$$
The first follows from $Z(1)=Z'(1)=T$ and second derivative bound 38, Taylor expanding first on the real axis and then vertically. The second follows from convexity using the tangent at $1+1.009 b$, where $I_+$ is at least $(1.009b)^2/(2(1+1.009b))$.

Write $W(w)=e^{w^2}$ and set
$$
 H(w)=W(w)e^{m(D(1-w)+h(w))} f(Z(1-w))
 =W(w)\left(e^{mF(w)}G(Z(w))-e^{m(D(1-w)+h(w))}\right).
$$
On the edge $\Re w=-d$,
$$
 |H(w)|\le |W(w)|\exp(m C+o(m)),\qquad C=1.493 b^2 ,
$$
interpreted in the limiting sense above. For $|y|\le\sqrt b$ the exponent per $m$ is bounded by $J_d-I_+(q_0a_d)-5000 b y^2\le C$. Elsewhere use the arc estimate where applicable and the trivial bound elsewhere. This gives $J_d+g-A-5000 b^2\le0$.

## Real saddles and the high tail

Take $r=b^{.43}$ and $-d\le s\le1-r$. Write
$$
 v=1-s,\quad X(s)=\frac{F'(s)}{Z'(s)}=P(s)+\frac{h'(s)}{Z'(s)},\quad
 F_x(w)=F(w)-xZ(w).
$$
We record the details to allow a tilt whose arc amplitude may be much larger than $b$. By the elementary estimates and unperturbed drop in [Astra 12](../a12/descent.md), $Z'(s)\ge1/200$ and
$$
 L_s(y)=D(s)-P(s)Z(s)-\Re(D(s+iy)-P(s)Z(s+iy))
$$
has $L_s'(y)\ge vy/500$ on $[0,1]$ and $L_s(y)\ge v/1000$ on $[1,\infty)$. For negative $s$ use the same comparison to $s=0$ there, since $164d<10^{-12}$ and $26d<10^{-12}$. For $x=X(s)$ we have $|x-P(s)|\le400 b$. The change to the derivative of the drop up to height 1 is bounded by
$$
 (20100+400\cdot38)b y\le .0001 v y
$$
by $b^{.57}\le10^{-9.12}$. Above height 1 the decrease in the drop is at most
$$
 10^{-6}v+10^4 b^2 + 6\cdot400 b\le.0001 v,
$$
since $\Re U\le10^{-6}v$, the linear term in $h$ has constant real part along the line, and $0\le\Re(z/(\sqrt b+z))\le1$. Thus
$$
 F_x(s)-\Re F_x(s+iy)\ge \frac v{2000}\min(y^2,1),\qquad
 Z'(s)X'(s)=F_x''(s)\ge v/1000 .
$$
All saddle lines used below are strictly inside the analytic strip.

At $s=-d$ one has $F'<0$ since $D'(-d)\le-d+44d^2$ and $h'(-d)\le b$. At $s=0$ we have $F'>0$. Hence $X$ is strictly increasing with a unique zero $s_0\in(-d,0)$ and $F(s)\ge F(s_0)$ throughout the interval. Taylor's estimate for $D$ and the derivative lower bound on $h$ give
$$
 F(s_0)\ge\tfrac12s_0^2-15d^3+.9987b(s_0+d)\ge1.498 b^2>C.
$$

Put $x_*=X(1-r)$. For $0\le v\le.01$, one has $.5v^2\le p-P(1-v)\le.55v^2$, since for $a=Tv$ the difference is
$\int_0^a t\sin t\,dt/(T\sin a)$ and $.99t\le\sin t\le t$ in this range. At $s=1-r$, $Z'(s)>1$ by the second derivative bound, so $|X(s)-P(s)|\le2b\le.012r^2$. Therefore $p-r^2\le x_*<p$. For $x_*\le x\le p$, the **unperturbed** saddle $\sigma_x=P^{-1}(x)$ satisfies $1-\sigma_x\le2r$. From Peng–Wu (25),
$$
 E(x)=\int_x^p\frac{1-\sigma_t}{t}\,dt\le4r^3<.0001 b .
$$
On the right edge, the modulus of $e^{mF_x(w)}$ is at most
$$
 e^{-.001bm}a_0(y)^m e^{-mx a_0(y)}.
$$
The second factor after the first exponential is at most $(ex)^{-m}$ for $x>0$. Hence by Peng–Wu (30), (31), uniformly in $y$,
$$
 \int_{(x_*,\infty)} |e^{mF_x(1+iy)}|\,d\nu(x)
 \le e^{-.0009bm+o(m)}.
$$
Indeed, on $[x_*,p]$ use $(ex)^{-m}=e^{-mB_{\rm PW}(x)+mE(x)}$ with $B_{\rm PW}$ from (23), on $[p,1]$ use $(ex)^{-m}$ directly, and on $[1,\infty)$ use (31). The subtracted term in $H$ divided by $W$ has modulus at most $e^{-.001bm}$ there by $\Re D(-iy)\le0$.

## Tilted reconstruction on a full interval

For $0\le x\le x_*$ set $s_x=X^{-1}(x)$. Write $\int_{(t)}$ for the upward integral on the line $\Re w=t$. Apply the saddle argument of Peng–Wu §§4.2, 15 to obtain
$$
 K(x)=\frac1{2\pi i}\int_{(1)}W(w)e^{mF_x(w)}dw
 =\frac{W(s_x)e^{mF_x(s_x)}}{\sqrt{2\pi m F_x''(s_x)}}(1+o(1)).
$$
The error is uniform for this fixed $b,A$. Indeed, move to the saddle line and substitute $y=t/\sqrt m$. On bounded $t$-intervals Taylor's estimate is uniform by compactness, on $|y|\le1$ there is Gaussian domination by the drop bound, and the remainder is exponentially small. The integrals are real by conjugation. All contour shifts here and below have vanishing horizontal sides by the window, the bounded real part of $h$, the bounds on $D'$ and the polynomial growth of the inverse real parts of $Z$ and $1/Z$. For fixed $m$ Fubini on the right follows from $G(a)\le1+a^{-m}$ and $|e^{mD(1+iy)}|=a_0(y)^m$.

Integrating $H$ on the right, equating to its left integral, and using the high tail and subtracted-term bounds gives
$$
 \int_{[0,x_*]} e^{mF_x(s_x)}\,d\nu(x)\le e^{mC+o(m)}. \tag{1}
$$
This uses the positive uniform prefactor for $K$ after removal of $m^{-1/2}$ and the main exponential.

Now fix $-b\le u\le3/4$. Apply Cauchy's formula to $H(w)/(w-u)$ on the same strip. On the left and for the high and subtracted terms on the right, the denominator costs at most a fixed factor. For each low energy on the right move to $s_x-1/m$ if $s_x<u$ and $s_x+1/m$ otherwise. Both lines are in the strip for large $m$, at distance at least $1/m$ from the pole. Along these shifts $F_x'$ is bounded uniformly in height for fixed $A,b$ since $s_x$ stays in a compact subinterval of $(-d,1)$, by the cotangent formula and the derivative bounds for $Z,D$. The drop bound therefore bounds each shifted integral by $O(m)e^{mF_x(s_x)}$. The choice of shifts is measurable and equality places the pole on the left of the shifted line. The sole residue occurs for $s_x<u$. By (1),
$$
 W(u)e^{m F(u)} R(1/Z(u))= H(u)=
 W(u)e^{mF(u)}\int_{0\le x\le x_*,\ s_x<u}e^{-mxZ(u)}d\nu(x)+O(e^{mC+o(m)}).
$$
On the residue range, monotonicity of $Z$ gives the simple comparison
$$
 -xZ(u)-F_x(s_x)=-F(s_x)+x(Z(s_x)-Z(u))\le -F(s_0).
$$
Also $F(u)\ge F(s_0)$. Applying (1) once more yields uniformly
$$
 R(1/Z(u))\le\exp(-.005 b^2m+o(m)).
$$

This real interval covers $t_2=1/Z(3/4)<1$ through $t_1=1/Z(-b)=Z(1+b)$ with $q_0t_1>1+.009 b$ by Taylor's estimate at 1. For $t\ge t_1$ apply the real gap bound. For $t\le t_2$ use $R(t)\le G(1/t_2)=t_2^m+R(t_2)$. This contradicts the normalization $\sup R=1$ and proves the theorem.
