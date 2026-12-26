# The single harmonic spectral multiplier

Consider a **single spherical harmonic degree** as multiplier,
at any angle, in the numerical quotient of [the spectral
argument](spectral.md). This is a more oscillatory class than
positive powers of the graph. The proof here uses angular moments
and the dimension-uniform [kernel bound](universal.md). It permits
arbitrary degrees and arbitrary positive semidefinite matrix kernels,
including all numbers of ambient and stabilizer rows.

For the sphere in $\mathbb R^n$ put $M=(n-1)/2$ and let $W$
be the normalized zonal harmonic of degree $k\ge1$. We only need
that $W$ is a real polynomial of parity $k$, $W(1)=1$ and
$$
 (1-t^2)W''-2MtW'+k(k+n-2)W=0. \tag{1}
$$
This specifies the usual normalized Gegenbauer polynomial,
equivalently the unique normalized polynomial solution by comparing
powers of $t$. Use $K,P$, the angular probability law $\mathbb E$
and the numerical quotient $\mathcal B_W(K,s,c)$ of
[the spectral proof](spectral.md). Thus $\overline W=\mathbb E W(t)>c$
and $c\ge\sup_{-1\le t\le s} W(t)$, with $-1<s<1$.
Then uniformly over these data, writing $\Lambda=\tfrac12\log(2\pi/e)$,
$$
 \boxed{\quad \log \mathcal B_W(K,s,c)\ge -n\Lambda-o(n) .\quad} \tag{2}
$$
The [uniform refinement](uniform.md) improves the right side to
$-n\Lambda+\tfrac12\log n-O(1)$ and also gives the Airy term in
the row-restricted case. Both proofs permit the weaker condition
$c\ge W(s)$ when $s\ge\sigma$ as defined below, even for an
individual even degree.

This concerns a method of upper bounds. It also holds for positive
mixtures of degrees with the thresholds estimated componentwise.
Indeed the reciprocal normalized quotient is then bounded by the
largest reciprocal normalized quotient among the individual degrees,
by summing their inequalities even for nonpositive differences.
A constant component cancels. Thresholds improved by cancellation
between different degrees are outside the assertion.

## Normalization and reduction

Set
$$
 a=\frac{k(k+n-2)}{2M^2},\qquad \sigma=\sqrt{\frac{2a}{1+2a}} .
$$
We can assume $s\ge .13$, since $\mathcal B_W\ge(.87/2)^{n/2}$
for smaller $s$ by $P\ge1$ and $W\le1$. The last bound follows
from (1), since
$$
 \frac{d}{dt}\left(W^2+\frac{1-t^2}{2aM^2}W'^2\right)
     =\frac{(2M-1)t}{aM^2}W'^2\ge0\qquad(0\le t\le1).
 \tag{3}
$$
Under the full supremum condition even $k$ gives no admissible
quotient since $W(-1)=1$. For odd $k$ the threshold $c$ is
nonnegative by $W(0)=0$. Under the relaxed endpoint condition
$s\ge\sigma$, $c\ge W(s)$ we have $c>0$ for both parities by
(5) below.

For the remaining proof use the **effective angle**
$$
 s_0=\max(s,\sigma),\quad d=1-s_0,\quad \tau=-\log s_0,\quad
 x=a\tau,\quad \gamma=\overline W^{1/M}.
$$
Define $w,\Phi,h,B,A,g$ by [the tangent lemma](tangent.md)
at $s_0$. We have $0<x\le1/4$. The scalar $s_0$ is used only
to estimate the objective. We keep the original $\overline W,c$.

By (1) of [the universal proof](universal.md), with an absolute
$c_0>0$, every admissible kernel with mean $q$ and price $P$
obeys
$$
 P((1-q)/2)^M\ge H_n=c_0 e^{-n\Lambda}/\sqrt n .
$$
Indeed $(1-e^{-\sqrt{n(1-q)}})/\sqrt{1-q}$ is bounded below.
Write $p^M=P(d/2)^M/H_n$.
The projection factor $L_n(s)$ there is at least
$(2\sqrt n)^{-1}(d/2)^M$ by
$1-\max(0,2s-1)^n\le\sqrt{2n(1-s)}$.
Since $(\overline W-c)/(1-c)\le\overline W$, it suffices to show
$$
 p\ge(1-o(1))\gamma. \tag{4}
$$
We argue along arbitrary sequences with $n\to\infty$.
By subsequences it suffices to treat $x\to0$ and $x$ bounded
below by a positive constant. In the latter range we will actually
exclude $p\le\gamma$ for all sufficiently large $n$ on the sequence.

## The principal interval

Write $\tau_*=-\log\sigma$. On the interval $0\le r\le\tau_*$
we have
$$
 W(e^{-r})=\exp(-M\Phi_M(r)),\quad
 \Phi_M(r)=\int_0^r w_M(v)\,dv,\qquad
 a\le w_M\le w\le 2a,\qquad w'_M\ge0 .
 \tag{5}
$$
In detail, while $W$ is positive use $w_M=tW'(t)/(M W(t))$
at $t=e^{-r}$. Equation (1) gives
$$
 w_M=a+\tfrac12(e^{2r}-1)
                   (w_M^2-(w_M+w'_M)/M).
$$
We have $w_M(0)=a$ and $w'_M(0)=(a^2-a/M)/(1+1/M)$.
For $k=1$ the solution is constant. Otherwise the derivative
is positive until any first zero of the derivative. At such
a zero with $w_M>a$, differentiation of
$w'_M=M w_M^2-w_M-2M(w_M-a)/(e^{2r}-1)$ gives $w''_M>0$,
which precludes a first zero.
Dropping the nonpositive term in the equation bounds $w_M$ above
by the smaller root $w$ of the quadratic equation without this term,
by continuity from zero. The roots first meet at $\tau_*$.
This uniform bound prevents $W$ from vanishing in the interval,
as claimed.

When $\sigma$ is bounded below by a positive constant,
$$
 0\le \Phi(r)-\Phi_M(r)=o(1)
      \qquad(0\le r\le\tau_*) \tag{6}
$$
uniformly, even when $\sigma\to1$.
Subtract the two quadratic equations to get
$$
 (w-w_M)\sqrt{1-2a(e^{2r}-1)}
 \le (e^{2r}-1)(w_M+w'_M)/(2M).
$$
Up to $(1-\epsilon)\tau_*$ the square root is at least $\sqrt\epsilon$
by convexity. The integral of the right side is at most
$(1+\tau_*)/(2M)$ by (5) and $e^{2\tau_*}-1=1/(2a)$.
On the final interval the integrated difference is at most
$2\epsilon a\tau_*\le\epsilon/2$. This gives (6).

## The oscillatory interval

Still assuming $\sigma$ bounded below, we show that
$$
 \gamma\ge g-o(1),\qquad
 \overline W\le e^{M(B+o(1))}\mathbb E |t|^{Mh}+c/2 .
 \tag{7}
$$
Use $\theta_*=\arccos\sigma$, $\nu=M-1/2$, and
$U(\theta)=(\sin\theta)^\nu W(\cos\theta)$.
By direct differentiation of (1),
$$
 U''+D(\theta)U=0,\qquad
 D(\theta)=(k+\nu)^2-\nu(\nu-1)/\sin^2\theta.
$$
On $[\theta_*,\pi/2]$, $D$ increases from
$M-1/2+(4M-3/2)a$ to a value at most $M^2(1+2a)$.
In particular $D\gg M/\sin^2\theta_*$.
The ratio $|U'(\theta_*)|/U(\theta_*)$ is $O(M/\sin\theta_*)$
by (5), using $\sigma$ bounded below.
For $J=U'^2+D U^2$, $0\le J'/J\le D'/D$.
Consequently throughout that interval
$$
 |W(\cos\theta)|\ll M W(\sigma)
                    (\sin\theta_*/\sin\theta)^\nu . \tag{8}
$$
There is a point in the interval within $O(\sin\theta_*/\sqrt M)$
of $\theta_*$ at which $U'=0$ and $U<0$. Indeed the angle of
$(U,-U'/b)$ has derivative at least $b=\sqrt{D(\theta_*)}$,
by differentiating it, and the interval contains a full rotation
for large $M$. At this point
$|U|\ge \sqrt{D(\theta_*)/D(\theta)}U(\theta_*)\gg M^{-1/2}U(\theta_*)$.
Under the full supremum condition, $k$ is odd and the negative
of this cosine is an allowed argument. For the relaxed condition
$c\ge W(s)\ge W(\sigma)$ by (5). In either case
$$
 c\ge W(\sigma)e^{-O(\sqrt M)} . \tag{9}
$$
If $s\ge\sigma$ we also have $c\ge W(s)\ge g^M$ by (5).
Otherwise $g^M\le W(\sigma)$. These prove the first part of (7).

On $|t|\ge\sigma$ we have by (6) and the tangent inequality
$W(t)\le e^{M(B+o(1))}|t|^{Mh}$.
The same is true on
$\sigma-M^{-1/4}(1-\sigma)\le|t|\le\sigma$, using (3) and (5)
to get $|W(t)|\le\sqrt 2 W(\sigma)$ there.
Indeed $h(1-\sigma)\le2a(1-\sigma)\le1/2$, so the change
of $h\log|t|$ there is $o(1)$.
For all smaller $|t|$, the ratio of sines in (8) is at most
$1-c_1 M^{-1/4}$ for some $c_1>0$, by comparing $1-t^2$
with $1-\sigma^2$. Thus (8) and (9) bound $|W(t)|$ by $c/2$.
This proves (7).

## The moment argument for $x$ bounded below

In this case $\sigma$ is bounded below, since $x=a\tau$ and
$\tau\le-\log(.13)$. We allow the slightly weaker hypothesis
$p\le\gamma e^{O(\log M/M)}$ for later use.
Put
$$
 J=\lfloor Mh/2\rfloor,\quad
 b_j=\mathbb E |t|^{2j},\quad
 Y_j=\gamma b_j^{-1/M}\qquad (0\le j\le J).
$$
From (7) and $\overline W>c$ we obtain
$$
 b_J\ge(\gamma/A)^M e^{-o(M)},\qquad
 g-o(1)\le Y_0\le\cdots\le Y_J\le A+o(1).
 \tag{10}
$$
In particular $1-d/Y_j\ge.05$ for large $M$, since
$g\ge1-s_0/2$ by [the tangent lemma](tangent.md).

For $0\le j<J$ set $\alpha_j=\sqrt{b_{j+1}/b_j}$.
The [antipodal tilt](antipodal.md) gives a kernel of angular
mean $\alpha_j$ and price at most
$P(1+1/\alpha_j)^2/(2b_j)$.
If $\alpha_j\ge .02$, the bound defining $H_n$ therefore gives
$$
 1-\alpha_j\ge (d/p)b_j^{1/M} e^{-O(1/M)}
              \ge (d/Y_j)e^{-O(\log M/M)} . \tag{11}
$$
For $\alpha_j<.02$ the last inequality holds directly by (10).
Put $\ell(v)=-\log(1-d/v)$. With absolute estimates uniform on
$1-d/v\ge.05$ we find
$$
 \log(Y_{j+1}/Y_j)=-\frac2M\log\alpha_j
 \ge\frac2M\,\ell(Y_j)(1-O(\log M/M)).
$$
Indeed $-\log(1-z)$ has derivative at most 20 on $0\le z\le.95$
and is at least $z$ there.
The function $d/\ell(e^X)$ is increasing in $X$.
Integrating on each $[\log Y_j,\log Y_{j+1}]$ by its lower endpoint
and summing gives
$$
 \int_{Y_0}^{Y_J}\frac{d}{v\ell(v)}\,dv
     \ge \frac{2Jd}M(1-O(\log M/M))=dh-o(1).
$$
By (10) the integral is at most the one from $g$ to $A$, up to $o(1)$,
as the integrand is at most 1. This contradicts
[the tangent estimate](tangent.md) since $x$ is bounded below.
This proves (4) in this range.

## The remaining regime $x\to0$

Here $s_0=s$ eventually. Otherwise $\sigma\ge.13$ and
$a(-\log\sigma)$ is bounded away from zero.
Fix $0<\eta<.01$ and put $r=s-\eta d$.
We have $r>\sigma$ eventually. In fact
$ad\to0$ implies $d/(1-\sigma)\to0$ whenever $a$ is bounded
below, whereas for $a\to0$ we have $\sigma\to0$ and $r\ge.12$.
Moreover
$$
 M a \log(r/\sigma)\longrightarrow\infty .
$$
For $a\to0$ use $Ma\ge1$. For $a$ bounded below use
$r-\sigma\ge(1-\sigma)/2$ eventually and
$a(1-\sigma)$ bounded below.
By (3) and (5), $|W(t)|\le\sqrt2 W(\sigma)$ on $|t|\le\sigma$.
The displayed limit and (5) imply that this is smaller than $W(r)$.
Hence $|W(t)|\le W(r)$ on $|t|\le r$.

As $\overline W>c\ge W(s)$, the angular probability law satisfies
$$
 \Pr(|t|>r)\ge\frac{W(s)-W(r)}{1-W(r)}
 \ \ge\ W(r)\frac{\log(s/r)}{2\log(1/r)}
 \ \ge\ e^{-o(M)} . \tag{12}
$$
The middle estimate follows from (5) on $[r,1]$ and
$1-e^{-u}\le u$, $e^u-1\ge u$. The log ratio is bounded below
by a positive constant depending on $\eta$,
while $-\log W(r)\le 2Ma\log(1/r)=o(M)$.

Finally, for every $\beta>0$ the angular Laplace transform obeys
$$
 \mathbb E e^{-M\beta(1-|t|)/d}
 \le 2\widetilde{\mathbb E} e^{-M\beta(1-t)/d}
 \le 2(1+\beta/p)^{-M}. \tag{13}
$$
Here $\widetilde{\mathbb E}$ uses the doubled kernel of
[the antipodal proof](antipodal.md), with even angular measure
and price $\widetilde P\le P$. The first inequality follows by
averaging over the two signs. For the second let $m(\beta)$
be the expectation after doubling.
The scalar tilt $e^{-M\beta(1-t)/(2d)}$ is a positive semidefinite
kernel by its nonnegative power series in $t$.
The bound defining $H_n$ applied to the tilted kernel of price
$\widetilde P/m(\beta)$ gives $-m'/(Mm)\ge m^{1/M}/p$.
Integrating proves (13).

By (12) the left side in (13) is at least
$\exp(-M\beta(1+\eta)-o(M))$. Therefore
$\liminf p\ge\beta/(\exp(\beta(1+\eta))-1)$.
Letting $\beta,\eta$ decrease to zero gives $\liminf p\ge1$,
which proves (4) since $\gamma\le1$. This completes (2).
