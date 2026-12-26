# The Airy correction without a separation hypothesis

Use the [finite graph](barrier.md) at arbitrary nonnegative integral
interlacing labels, $p$ ambient rows and $m=n-2p-1$. There is an
absolute $C$ such that, for every sufficiently large $m$ and every
finite nonnegative trial vector of positive norm,
$$
 \boxed{\quad
 \log P+\frac m2\log\frac{1-q}2
 \ \ge -m\Lambda+\alpha(\pi^2m/6)^{1/3}
 -\log\binom{n/2-1}{p-1}-C(p+\log^2 m).\quad} \tag{1}
$$
Here $\alpha$ is the ground energy of $-d^2/dt^2+t$ on the Dirichlet
half-line, equivalently the smallest positive root of
$\operatorname{Ai}(-\alpha)=0$. This proof does not assume any lower
bound on inter-row gaps beyond interlacing. It also has no upper or
lower size hypotheses on the weights.

## Test function

Set $L=\log m$, $T_*=\pi^2/6$, $\ell=(mT_*)^{1/3}$ and $B=L^2$.
Let $f$ be the positive Dirichlet ground state for the half-line
potential $\min(r,L)$, of energy $\alpha_L$. Then
$$
 \alpha-O(e^{-L})\le\alpha_L\le\alpha.
$$
Here are details. The variational infimum is at most $\alpha$ by
testing the Airy state. For $L>\alpha+2$ it is attained since
mass escaping to infinity costs energy $L$ per unit of squared norm.
More explicitly, a normalized minimizing sequence has a weak $H^1$
limit, with strong local $L^2$ convergence on a subsequence. In
the energy minus $L$ times the squared norm the potential is compactly
supported, so the limit attains the infimum without mass loss.
Take the state nonnegative by absolute value. The equation and uniqueness
of the initial value problem make it positive in the interior.
On $r\ge L$ it decays with log derivative $-\sqrt{L-\alpha_L}$.
On $r\ge\alpha+1$, $f''\ge f$ and decay at infinity imply $f'+f\le0$
by differentiating $e^{-r}(f'+f)$. Normalization and the kinetic
energy bound give a uniform supremum bound. Thus testing this state
in the linear potential costs $O(e^{-L})$ extra, as asserted.

For $r>0$ the elementary bounds are
$$
 |f'/f|\le \sqrt L+1/r,\qquad
 |f''/f|\le L+\alpha,\qquad
 |f'''/f|\le 1+(L+\alpha)|f'/f|
$$
with one-sided third derivatives at $L$. For the first bound,
$f''\le Lf$ implies $f'+\sqrt L f\ge0$ by decay at infinity.
The Wronskian with $\sinh(\sqrt L r)$ gives the opposite estimate
$f'/f\le\sqrt L\coth(\sqrt Lr)\le\sqrt L+1/r$.
The other estimates follow from the equation. For $r\le1$ it also
gives
$$
 |f'''/f|+|f''''/f|\ll 1+|f'/f|.
$$

Put $F(t)=f((t+B)/\ell)$ on $t\ge-B/2$ and continue it by the
exponential with matching value and derivative to $t<-B/2$. Then
$F>0$ and, with derivatives in $t$,
$$
 |F'/F|\ll 1/B,\qquad |F''/F|\ll 1/B^2 .
$$
The second bound holds piecewise and $F'$ is continuous. In particular
$F(t-u)/F(t)$ is bounded by an absolute constant for $|u|\ll L$.

## Local estimate

At a vertex use $a_e,\delta_e,Z,S_k,D,X_\lambda$ of the
[moment proof](moments.md). Define
$$
 Z'(t)=1-\sum_e a_e F(t-\delta_e)/F(t).
$$
All sums include exits from the trial support. Our claim is that
$Z'/Z\ge1/2$ everywhere and that on $t\ge -B/4$ one has
$$
 \frac m2\log\frac{Z'(t)}{Z}
 \ge \ell\alpha_L-(t+B)-\frac m2 D-O(p+L^2). \tag{2}
$$

To see this put $y=Z'/Z-1$. Taylor's theorem to first order and
the uniform second moment show $|y|\ll 1/B$ everywhere. We may
therefore use $\log(1+y)\ge y-O(y^2)$. On $t\ge-B/4$, all the
arguments in Taylor's theorem are above $-B/2$, and the second
derivative bound there improves to $O(L/\ell^2)$. Thus
$$
 m y^2\ll m B^{-2}|S_1|^2+mL^2/\ell^4
        \ll p+o(mD)+O(1).
$$
This uses the first bound of (5) in the moment proof, squaring
by multiplying the absolute and refined estimates. Here and below
$o(mD)$ denotes a uniform multiple of $mD$ with coefficient tending
to zero.

For $t\ge -B/4$ write
$$
 y=\frac{F'}{F}S_1-\frac{F''}{2F}S_2+E.
$$
If $r=(t+B)/\ell\ge1/2$, the third derivative bound on $r\ge1/3$
and the absolute third moment give $m|E|\ll L^{3/2}$. The Taylor
estimate is valid across $r=L$ by continuity of $f''$.
For $r<1/2$, expand through the **signed** third moment and bound
the fourth-order remainder by the absolute fourth moment. Throughout
the required interval $1/r$ is bounded by $4\ell/B$ for large $m$.
Thus
$$
 m|E|\ll (1+\ell/B)|S_3|+\frac{1+\ell/B}{\ell}
        \ll O(1)+o(mD).
$$
Indeed $(1+\ell/B)L^3=o(\sqrt m)$, so the term with $\sqrt D$
is $o(1+mD)$ by the arithmetic-geometric mean inequality.

Similarly (5) gives
$$
 m|(F'/F) S_1|\ll p+o(mD),\qquad
 m|(F''/F)(S_2-4T_*)|\ll O(1)+o(mD),
$$
using $mL^3/\ell^2=o(\sqrt m)$. Consequently
$$
 \frac m2\log(1+y)\ge
 -mT_*F''/F-O(p+L^2)-o(mD).
$$
Since $-mT_*F''/F=\ell(\alpha_L-\min(r,L))$, we obtain (2).

## Applying the test

Normalize $\sum_\lambda v_\lambda^2=1$ and write expectation
$\mathbb E$ for the squared-entry law. At a vertex let
$t_\lambda=\log P-X_\lambda$, so across an outgoing edge it changes by
$-\delta_e$. In the [ground-state proof](barrier.md) multiply
$\theta(u)$ by the ratio of the two $F$ values at destination and
source. This ratio reverses reciprocally. Exactly the same edge
inequality now yields $1-q\ge \mathbb E Z'(t_\lambda)$.
The rare lower tail of $t=t_\lambda$ satisfies
$$
 \mathbb E e^{-t}\le1,\qquad
 \mathbb P(t<-B/4)\le e^{-B/4},\qquad
 \mathbb E(|t|\mathbf1_{t<-B/4})\le (1+B/4)e^{-B/4},
$$
using $X_\lambda\le\log(D_\lambda/d)$ and the definition of $P$.

The strengthened Jensen estimate from [the moment proof](moments.md)
gives at every vertex
$$
 X_\lambda+\frac m2\log(Z/2)
 \ge -m\Lambda+\log(m^me^{-m}/m!)
      -\log\binom{n/2-1}{p-1}+\frac m2D .
$$
Add $t+(m/2)\log(Z'/Z)$ and take expectations.
The latter log is at least $-\log2$ on the rare tail. Elsewhere
(2) applies, canceling the entropy error. The tail loss is $o(1)$.
Jensen on $Z'$ and Stirling's bound finish (1).
