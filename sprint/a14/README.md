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
