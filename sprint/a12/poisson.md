# Poisson tilt through the endpoint saddle

This strengthens the [vertical descent lemma](descent.md) for the
[displaced Poisson tilt](../a14/README.md). It allows the endpoint
$s=1$ itself and gives a high-energy cutoff within $2b$ of $p$.
The input arc estimate and the normalization are unchanged.

Use $0<b\le10^{-8}$ for the vertical estimates, $d=2b$, $L=1+d$,
$z=w+d$, and
$$
 h(w)=U(w)-\lambda b z-10^4 b^2\frac{z}{\sqrt b+z},
 \qquad 0\le\lambda\le .1.
$$
Here $U$ is defined as in the Poisson tilt proof by an even measurable
datum $0\le g\le10^{-6}$ supported on $4\le|t|\le20$, with
$U'(-d)=b$. Thus $|U'(s)|\le b$ on the real interval $[-d,1]$,
by bounding the cosecant squared by inverse hyperbolic sine squared.
Consequently $|h'(s)|\le3b$. Let $v=1-s$,
$X(s)=P(s)+h'(s)/Z'(s)$, $F=D+h$ and $F_x=F-xZ$.

**Claim.** For $-d<s\le1$ and $x=X(s)$,
$$
 F_x(s)-\Re F_x(s+iy)
 \ge \left(\frac{v}{2000}+\frac b{40}\right)\min(y^2,1),
 \qquad Z'(s)X'(s)=F_x''(s)\ge\frac{v}{1000}+\frac b{20}.
$$
The endpoint remains nondegenerate for every fixed $b>0$.

## Proof

Write $\alpha=\pi/L$, $\theta=\alpha(s+d)$, $c=\cos\theta$,
$C=\cosh(\alpha(y-t))$ and
$$
 R(s,y)=\Re U(s+iy)=\frac{\sin\theta}{2L}\int\frac{g(t)}{C-c}\,dt .
$$
We have $0\le R\le10^{-6}v$ by the mass of the strip Poisson kernel.
For $|y|\le1$ we have $C\ge1000$ on the support. Now
$$
 \frac{\partial_y^2(1/(C-c))}{1/(C-c)}
 =\alpha^2\frac{C^2+Cc-2}{(C-c)^2}\le11.
$$
Thus $\partial_y R(s,y)\le11\cdot10^{-6}vy$ for $0\le y\le1$ by
evenness. The real part of the linear term in $h$ stays constant
vertically, and the last term has nonincreasing real part for $y\ge0$.

For $s\ge1/2$, differentiating $R$ in $s$ at height zero gives
$$
 U'(s)=\frac{\alpha}{2L}\int g(t)\frac{Cc-1}{(C-c)^2}\,dt\le0.
$$
In this formula $C=\cosh(\alpha t)$. For $v\le10^{-4}$ one has
$c\le-1/2$. Then $-h'(s)\ge-U'(s)\ge.4b$, by comparison with the
formula at $s=-d$ and
$$
 \frac{(1-Cc)(C-1)}{(C-c)^2}
 \ge\frac{C(C-1)}{2(C+1)^2}\ge.4.
$$

Put $J_s(y)=Z(s)-\Re Z(s+iy)$. In the drop for $F_x$ the contribution
from changing $x$ from $P(s)$ to $X(s)$ is
$-h'(s)J_s(y)/Z'(s)$. For $s\ge1/2$ this is nonnegative and
nondecreasing for $y\ge0$ by the signs of $Z'$ in the descent lemma.
For $s<1/2$ the contribution can cost at most $36b$ in the drop and
$228by$ in its derivative on $0\le y\le1$, by
$Z'(s)\ge1/2$, $|Z|\le3$, $|Z''|\le38$. Since $v>1/2$ in this latter
case, the unperturbed bounds $vy/500$ on the derivative and $v/1000$
on the tail in the descent lemma show that the full drop has derivative
at least $.0019vy$ on $[0,1]$ and is at least $.0009v$ for $y\ge1$.
These estimates apply on the whole interval $-d<s\le1$.

For $v\ge10^{-4}$ these bounds already imply the claim. In the
remaining case, $0\le v\le10^{-4}$, we retain the positive contribution
from changing $x$. Indeed for $0<y\le1$,
$$
 J_1'(y)=\frac{\sinh(\pi y)-\pi y}{2y^2\cosh^2(Ty)}
 \ge\frac{5y}{13},\qquad
 |J_s'(y)-J_1'(y)|\le300vy.
$$
The first estimate uses $\cosh\pi<12$, and the second integrates
$Z'''$ over the rectangle joining $s$ to $1+iy$. Hence $J_s'(y)\ge.3y$
there and $J_s(y)\ge.15$ for $y\ge1$. With $-h'(s)\ge.4b$ and
$Z'(s)\le T<2$, the extra derivative is at least $.06by$ and the
extra tail drop at least $.03b$. Integration and conjugation finish
the proof.

## High-energy cutoff

By the endpoint derivative bounds,
$$
 p-2b\le x_*:=X(1)\le p-.2b.
$$
For $x_*\le x\le p$, let $\sigma_x=P^{-1}(x)$.
Then $1-\sigma_x\le\sqrt{3(p-x)}$ since $p-P(1-v)\ge v^2/3$
on $[0,1]$. This follows from
$p-P(1-v)=p\int_0^{Tv} t\sin t\,dt/\sin(Tv)$ by the sine chord bound.
Therefore the excess exponent of Peng–Wu (25) satisfies
$$
 E(x)=\int_x^p\frac{1-\sigma_t}{t}\,dt
 \le\frac{4\sqrt{3}}{3}(2b)^{3/2}<7b^{3/2},
$$
using $x_*>1/2$. The right-edge cost per $m$ is then at most
$-\lambda b+7b^{3/2}+o(1)$ by the same dual envelope as in
the Poisson tilt proof. Whenever $\lambda\ge8\sqrt b$, it is
strictly negative in the limit. The shifted line in the reconstruction
when $s_x\ge u$ may be taken at $\min(1,s_x+1/m)$ because $u\le3/4$.
All the contributing saddle lines are in a compact subinterval of
$(-d,1]$, and $U$ is holomorphic through the right edge by its
cotangent formula.
