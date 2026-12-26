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
Even $k$ gives no admissible quotient since $W(-1)=1$.
For odd $k$ the threshold $c$ is nonnegative, by $W(0)=0$.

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
By odd parity the negative of its cosine is an allowed argument
in the threshold supremum. Hence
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
$\tau\le-\log(.13)$. Assume $p\le\gamma$ and set
$$
 J=\lfloor Mh/2\rfloor,\quad L=\lceil 1000\log M\rceil,\quad
 b_j=\mathbb E |t|^{2j},\quad
 m_j=\mathbb E |t|^{2j}((1+t)/2)^{2L},\quad
 Y_j=\gamma m_j^{-1/M}\qquad (0\le j\le J).
$$
All the angular moments of odd orders are nonnegative by tensor
products of positive kernels as in [the spectral proof](spectral.md).
Consequently $m_j\ge2^{-2L} b_j$ by binomial expansion.
From (7) and $\overline W>c$ we obtain
$$
 b_J\ge(\gamma/A)^M e^{-o(M)},\qquad
 g-o(1)\le Y_0\le\cdots\le Y_J\le A+o(1).
 \tag{10}
$$
In particular $\log(1/b_j)=O(M)$ independent of how fast $k$
grows, and $1-d/Y_j\ge.05$ for large $M$, since
$g\ge1-s_0/2$ by [the tangent lemma](tangent.md).

For $j\ge1$ put $\alpha_j=\sqrt{m_j/m_{j-1}}$. This is
nondecreasing by log convexity. Under the probability law tilted by
$|t|^{2j}((1+t)/2)^{2L}$, write $\mathbb E_j$ for expectation.
Hölder gives $\alpha_j\le\mathbb E_j|t|$ by log convexity of
the moments at exponents $2j-2,2j,2j+1$.
On the other hand multiplying $K$ by $t^j((1+t)/2)^L$
gives a positive semidefinite kernel with price $P/m_j$ and mean
$\mathbb E_j t$. The bound defining $H_n$ therefore shows
$$
 \alpha_j\le 1-d/Y_j+\delta_j,\qquad
 \delta_j=2\mathbb E_j[|t|\mathbf 1_{t<0}],
 \tag{11}
$$
using $p\le\gamma$.

The total error $\sum_{j\le J,\ \alpha_j>.02}\delta_j$ is $O(1)$.
Here are details since $J$ need not be polynomial.
On $|t|<.01$ and after $r$ consecutive indices with
$\alpha_i>.02$ ending at $j$, the contribution is at most
$2(.01)^{2r}m_{j-r}/m_j\le2\cdot4^{-r}$.
These indices form a terminal interval, so take $r$ counting
from its start and sum the geometric bound.
On $t\le-.01$ the contribution is at most
$$
 2(.99)^{2L-2}\,
 \frac{\mathbb E |t|^{2j}(1-|t|)^2}{b_j}.
$$
The fraction is bounded by $\min(1,C M^2/j^2)$.
Indeed when $|t|^j\le b_j$ bound the integrand by
$b_j |t|^j(1-|t|)^2\le4 b_j/j^2$.
Otherwise $1-|t|\le\log(1/b_j)/j\ll M/j$ by (10).
This proves the summability assertion.

Put $X_j=\log Y_j$ and $\ell(v)=-\log(1-d/v)$.
By (11), when $\alpha_j>.02$ we have
$$
 X_j-X_{j-1}=-(2/M)\log\alpha_j
       \ge(2/M)(\ell(Y_j)-50\delta_j).
$$
For smaller $\alpha_j$ the same holds with no error term by (10).
The function $F(X)=d/\ell(e^X)$ and its first derivative are
bounded by absolute constants on $[X_0,X_J]$.
Indeed $\ell(v)\ge d/v$ and
$F'(X)=d^2/(e^X(1-de^{-X})\ell(e^X)^2)$.
On each interval $[X_{j-1},X_j]$ integrate $F$ over the terminal
segment of length
$$
 u_j=\min(X_j-X_{j-1},2\ell(Y_j)/M).
$$
This gives at least $u_jF(X_j)-O(u_j^2)$. The sum of squares is
$O(1/M)$ because $u_j\ll1/M$ and the total length is bounded.
By the derivative inequality and summability just proved,
$$
 \int_{Y_0}^{Y_J}\frac{d}{v\ell(v)}\,dv
     \ge 2Jd/M-O(1/M)=dh-o(1).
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
 \le 2\mathbb E e^{-M\beta(1-t)/d}
 \le 2(1+\beta/p)^{-M}. \tag{13}
$$
For the first inequality compare the exponential at $t$ and $-t$
using nonnegative odd moments. For the second let $m(\beta)$
be the expectation with $t$ in place of $|t|$.
The scalar tilt $e^{-M\beta(1-t)/(2d)}$ is a positive semidefinite
kernel by its nonnegative power series in $t$.
The bound defining $H_n$ applied to the tilted kernel of price
$P/m(\beta)$ gives $-m'/(Mm)\ge m^{1/M}/p$.
Integrating proves (13).

By (12) the left side in (13) is at least
$\exp(-M\beta(1+\eta)-o(M))$. Therefore
$\liminf p\ge\beta/(\exp(\beta(1+\eta))-1)$.
Letting $\beta,\eta$ decrease to zero gives $\liminf p\ge1$,
which proves (4) since $\gamma\le1$. This completes (2).
