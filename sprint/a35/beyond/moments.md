# Logarithmic moments of the finite transition weights

This note strengthens [the ground-state argument](barrier.md). We work at
one vertex, abbreviating $M=M_\lambda$, $Z=Z_\lambda$. Constants in
$O$ and $\ll$ are absolute unless indexed, valid for all sufficiently
large $m=n-2p-1$ with no constraints on labels, separations or $p$.

Let $\omega(t)$ be the positive density in (2) of [the barrier proof](barrier.md),
including $1/\pi$, of total mass $Z$. Write
$$
 z_e=u+1/2,\qquad a_e=T_\lambda(u)\theta(u)
$$
for the allowed outgoing edges at this vertex. Thus $|z_e|\ge b+1$
and $\sum_e a_e=1-Z$. We retain the full graph even if the trial has
finite support. Define
$$
 W(z)= M(z-1/2)\sqrt{\frac{z-b}{z+b}}
     = \sqrt{z^2-b^2}
       \frac{\prod_j(z^2-g_j^2)}{\prod_i((z-1/2)^2-h_i^2)},\qquad
 \Psi(z)=\frac12\log\frac{z+b}{z-b}.
$$
Use branches off $[-b,b]$ for which $zW(z)\to1$, $\Psi(z)\to0$.
Let $\psi(t)=\frac12\log((b+t)/(b-t))$ for $|t|<b$ and
$\psi_e=\Psi(z_e)$.

## Exact identities

The residues of $W$ at the real poles outside $[-b,b]$ are $a_e$,
and its upper boundary value on $(-b,b)$ is $-i\pi\omega(t)$.
The upper boundary value of $\Psi$ is $\psi(t)-i\pi/2$.
Integrating $W\Psi^k$ around the poles and cut gives for each $k\ge1$
$$
 \sum_e a_e\psi_e^k+
 \int_{-b}^b\operatorname{Re}(\psi(t)-i\pi/2)^k\,\omega(t)\,dt=0. \tag{1}
$$
Indeed the product is $O(z^{-2})$ at infinity, its small end circles
vanish by the integrable inverse square-root times logarithms, and
its lower and upper values are conjugate. For $k=0$ the sum in (1)
equals 1. In particular there is no label separation error in the
second moment.

A useful rational function is
$$
 Q(z)=\sqrt{z^2-b^2}\,W(z)
     =1+\sum_e\frac{a_e\operatorname{sgn}(z_e)\sqrt{z_e^2-b^2}}{z-z_e}.
$$
It is nonnegative and concave on $[-b,b]$, since on the interior
$$
 Q(t)=\pi\sqrt{b^2-t^2}\,\omega(t)
     =1-\sum_e a_e\,\frac{\sqrt{z_e^2-b^2}}{|z_e-t|}.
$$
Its mean against the symmetric arcsine measure is $Z$, so $Q\le 4Z$.
Indeed join a maximizer to zero heights at both ends by straight
segments. The resulting triangle after division by its maximum
has arcsine mean at least $1/\pi$,
since the triangle has ordinary integral $b$ and the arcsine density
is at least $1/(\pi b)$. We use only this latter bound.

Taking the mean of the values at both endpoints yields
$$
 \sum_e a_e(\cosh\psi_e-1)\le Z. \tag{2}
$$
Here $\cosh\psi_e=|z_e|/\sqrt{z_e^2-b^2}$.
Thus all absolute moments of orders $k\ge2$ of the outside variable
are at most $C_k Z$, and the inside moments are bounded in the same
way since $Q\le4Z$. For the latter observation,
the arcsine measure becomes $\operatorname{sech} y\,dy/\pi$
under $y=\psi(t)$.

## Replacing derivatives by differences

Let $L=\log m$ and $U$ denote the uniform probability measure on
$[-b,b]$. Use the entropy
$$
 R(t)=m\omega(t)/Z,\qquad
 D=\int(R-1-\log R)\,dU,\qquad d\kappa(t)=R(t)dU(t).
$$
Thus the inequality (3) in [the barrier](barrier.md) can retain the
additional nonnegative term $mD/2$ on the right, by using the exact
gap in Jensen. We use $D$ locally for this scalar, never for a
representation dimension. We will need
$$
 \kappa(R>2)\ll D,\qquad
 \int |R-1|\,dU\ll \sqrt D. \tag{3}
$$
Both follow directly by comparing $r-1-\log r$ with
$(r-1)^2/(1+r)$ for $r>0$ and using Cauchy–Schwarz.

For the site coordinate
$$
 X_\lambda=\sum_i I(h_i)-\sum_j I(g_j)-\log m!
                  -\log\binom{n/2-1}{p-1}
$$
one has $X_\lambda\le\log(D_\lambda/d)$. Its increment $\delta_e$
under the move $e$ is
$$
 \delta_e=\int_{-1/2}^{1/2}2\Psi(z_e+u)\,du.
$$
This follows by differentiating $I$ and using the oddness of $\Psi$
for the downward moves. Write $d_e=|z_e|-b\ge1$. The midpoint error
and elementary log estimates give
$$
 |\delta_e-2\psi_e|\ll d_e^{-2},\qquad
 |\delta_e|\ll |\psi_e|\ll L.
$$
For the first bound $|\Psi''|\ll d_e^{-2}$ throughout the integration
interval. For the second, the maximal absolute value there is at most
twice $|\psi_e|$ by halving $d_e$ in the log formula.

A sharper averaged midpoint error follows from concavity near the ends,
$$
 \sum_e a_e/d_e^2\ll Z(1/m+D). \tag{4}
$$
To prove it, for $1\le r\le2$ use
$$
 Q(b-r)+Q(-b+r)-Q(b)-Q(-b)
 =2\sum_e a_e\cosh\psi_e
       \frac{2br-r^2}{z_e^2-(b-r)^2}.
$$
For $d_e\le b$, the factor after $a_e$ on the right is at least
$c\sqrt b/d_e^{3/2}$ by factoring its denominator. Divide by $\sqrt b$
and integrate over $1\le r\le2$. The left side is at most a constant
times the mass of $\omega$ in the two endpoint strips of width 2,
hence is $O(Z(1/m+D))$ by (3). For $d_e>b$, use
$d_e^{-2}\ll b^{-2}(\cosh\psi_e-1)$ and (2).

## Moment estimates

For $S_k=\sum_e a_e\delta_e^k/Z$ the bounds needed below are
$$
\begin{aligned}
 |S_1|&\ll \min(1,pL^2/m+LD),\\
 |S_2-4T_*|&\ll L^2(\sqrt D+1/m),\qquad T_*=\pi^2/6,\\
 |S_3|&\ll L^3(\sqrt D+1/m).
\end{aligned} \tag{5}
$$
In addition $\sum_e a_e|\delta_e|^k/Z\ll_k1$ for each fixed $k\ge2$
by (2). The absolute bound on the signed first moment follows from
(1), the inside absolute moment bound and
$\sum_e a_e/d_e^2\ll Z$ by (2).

For $D\le1$, replacing $\delta_e$ by $2\psi_e$ in the $k$th moment
costs $O(L^{k-1}(1/m+D))$ by (4). In (1), replacing $\kappa$ by $U$
costs $O_k(L^k\sqrt D+m^{-2})$, by (3) on $|\psi|\le5L$ and the
arcsine tail estimate beyond it. Under $U$ the variable $y=\psi(t)$
has density $\operatorname{sech}^2 y/2$ and second moment $\pi^2/12$
by the beta integral, or by integrating the geometric expansion on
$y>0$. Hence (1) at $k=2,3$ gives (5) for these indices. The case
$D>1$ is immediate from the absolute bounds.

For $S_1$ we need better than a square-root dependence on the entropy.
Directly from (2) in [the barrier proof](barrier.md), for $0<t<b$,
$$
 0\le \log\frac{\omega(-t)}{\omega(t)}
  =\sum_i\log\frac{h_i^2-(t-1/2)^2}{h_i^2-(t+1/2)^2}
 \le\sum_i\log\frac{h_i-t+1/2}{h_i-t-1/2}
 \le\frac{p}{b-t}.
$$
Consequently the integral of $\psi$ against $\kappa$ has absolute value
at most $O(pL^2/m+LD)$.
Indeed on $R(-t)\le2$ bound the difference of the densities
by $(2/m)\min(1,p/(b-t))$ and integrate against
$\frac12\log(2b/(b-t))$. On $R(-t)>2$ use (3) through $|\psi|\le5L$,
and then the arcsine tail estimate. Now (1) at $k=1$ and (4)
give the remaining assertion.
