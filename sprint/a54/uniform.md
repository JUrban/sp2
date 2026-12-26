# Uniform angular degree law with a remainder

The [sublinear theorem](../a27/law.md) extends to **every nonnegative combination of two adjacent harmonics**, including either single harmonic and weights varying with dimension. The same proof gives a rate of convergence. One simplification is a discrete energy identity in place of a local mass estimate.

Use the notation of [a06](../a06/powers.md). Let $g=k/n$ range over a compact subinterval of $(0,\infty)$ and put
$$
 \sigma=\frac{2\sqrt{g(1+g)}}{1+2g},\qquad S=\sigma^2,\qquad
 \kappa=\frac{1}{4(1+2g)}=\frac{\sqrt{1-S}}4 .
$$
Choose $0\le u\le1$ arbitrarily and set
$$
 R=(1-u)H_k+uH_{k-1},\qquad s=\max\{t:R(t)=0\},
 \qquad F=R^2/(t-s).
$$
The normalization of $R$ has no effect on the problem. Write $K=K_{k-1}(1)$ and $s_0$ for the largest zero of $K_{k-1}$. Let $L$ be the supremum of $\log(K[J]_0/J(1))$ over real polynomials $J=QF$ with $\deg Q\le D$, all $[J]_l\ge0$, $[J]_0>0$ and $J\le0$ on $[-1,s_0]$.

**Theorem.** Uniformly as $D\to\infty$ and $n/D\to\infty$,
$$
 \boxed{\displaystyle
 L=\kappa D\log(n/D)
   +O\!\left(D+D^{1/3}(\log D)^{2/3}\log(n/D)\right).} \tag{1}
$$
The constants depend only on the compact interval. In particular for $k/n\to g_*>0$ and sufficiently small fixed $d>0$, the upper and lower limits in $n$ at $D=\lfloor dn\rfloor$ of $L/n$ are both
$$
 \frac{d\log(1/d)}{4(1+2g_*)}+O(d).
$$
Indeed the uniform estimate holds once $D$ and $n/D$ exceed fixed constants. The law concerns the prescribed factors $F$. The multiplier in the construction is common to the whole weight interval.

Put
$$
 T=\log(n/D),\qquad \eta=(\log D/D)^{2/3}+\sqrt{D/n}.
$$
We prove (1) with error $O(D+D\eta T)$, which suffices since $Te^{-T/2}$ stays bounded. All constants below are uniform in $g,u$ unless a further fixed parameter is displayed.

## Roots, norms and tails

Write $x_i$ for the largest zero of $H_i$. Interlacing gives $x_{k-1}\le s\le x_k$ and $s_0<x_{k-1}$. We will use
$$
 s_0,s,x_k=\sigma+O(n^{-2/3}),\qquad 0\le x_k-s\ll1/n. \tag{2}
$$
In the orthonormal basis $H_i/\sqrt{h_i}$ the Jacobi matrix $A$ of multiplication by $t$ has zero diagonal and edge weights
$$
 d_i^2=\frac{(i+1)(i+n-2)}{(2i+n-2)(2i+n)}.
$$
They increase with $i$ for $n>4$ and near $k$ satisfy $d_i=\sigma/2+O((1+|i-k|)/n)$. The largest eigenvalue of the leading $k$ by $k$ block is at most $\sigma+O(1/n)$ by row sums. On two disjoint blocks of $\lfloor n^{1/3}\rfloor$ consecutive indices at its upper end with one unused index between them, take the positive sine vectors. Their Rayleigh quotients are at least $(\sigma-O(n^{-2/3}))\cos(\pi/(1+\lfloor n^{1/3}\rfloor))$. All linear combinations have the same lower bound, so the second largest zero of $H_k$ also lies within $O(n^{-2/3})$ of $\sigma$. The Christoffel–Darboux formula gives a zero of $K_{k-1}$ between these top two zeros. Strict positivity of the sum $\sum_{i<k}H_i$ at and above $x_{k-1}$ gives the other bound.

For the short gap in (2), the positive residues of $H_{k-1}/H_k$ sum to $k/(n+2k-2)\gg1$. By the lowering identity the residue at $x_k$ equals
$$
 (1-x_k^2)\frac{(n-2)/2+k-1}{(k+n-3)((n-2)/2+k)}=O(1/n).
$$
When $s<x_k$, the remaining poles lie below $s$ and together contribute $\gg1$ to the ratio there, since the denominators are at most two. The ratio at $s$ is nonpositive, including at $u=1$, which proves $x_k-s\ll1/n$.

The binomial dimensions and orthogonality give
$$
 K\asymp h_k,\quad F(1)\asymp h_k^2,\qquad
 \int R^2\,d\nu\asymp h_k
$$
for normalized spherical coordinate measure $d\nu$. The polynomial $p=R/(t-s)$ has nonnegative coefficients $a_j=[p]_{k-j}$ for $1\le j\le k$. Indeed it is orthogonal to $(t-s)$ times every polynomial through degree $k-2$, hence proportional to the reproducing kernel through degree $k-1$ evaluated at $s$. The constant of proportionality is positive by $R'(s)>0$ and interlacing gives the signs. In particular $a_1=(1-u)(n+2k-2)/k$, allowing zero at $u=1$. Thus $F=Rp$ has nonnegative harmonic coefficients and
$$
 0\le[F]_0=u a_1 h_{k-1}\ll h_k,\qquad
 [(1+t)F]_0=(1+s)[F]_0+\int R^2\,d\nu\gg h_k. \tag{3}
$$
The latter inequality allows the whole weight interval. For any polynomial $f$,
$$
 [fF]_0=f(s)[F]_0+\int\frac{f(t)-f(s)}{t-s}R^2\,d\nu. \tag{4}
$$
For $0<\Delta\le1-\sigma$ and $n\Delta$ sufficiently large,
$$
 \int_{|t|\ge\sigma+\Delta}R^2\,d\nu\ll h_k\exp(-c n\Delta^2). \tag{5}
$$
Take the moment of order $2\lfloor c_0 n\Delta\rfloor$. Truncation of $A$ through $k+2\lfloor c_0n\Delta\rfloor+1$ is exact for this moment, and row sums are at most $\sigma+\Delta/2$ for small fixed $c_0$ by the formula for $d_i$. Markov's moment bound gives (5).

## A discrete lower bound for polynomial mass

For $r=\sigma-\eta$ and every real polynomial $Q$ through degree $D$,
$$
 \int Q^2 R^2\,d\nu \gg \frac{\eta}{D} h_k \|Q\|_{[-r,r]}^2. \tag{6}
$$
Here and below the interval norm is the supremum. Fix $x$ attaining the norm and let $v$ be the unit vector of orthonormal coefficients of $R/\|R\|_{L^2(d\nu)}$, supported on $k-1,k$. Start $y_{k-1},y_k$ at these entries and extend in both directions to $[k-1-D,k+D]$ by
$$
 d_i y_{i+1}+d_{i-1}y_{i-1}=x y_i .
$$
Set $y=0$ outside. On the interior of this interval,
$$
 E_i=d_i^2(y_i^2+y_{i+1}^2)-xd_i y_i y_{i+1},\qquad
 E_i-E_{i-1}=(d_i^2-d_{i-1}^2)y_i^2 .
$$
The identity follows by replacing $d_i y_{i+1}$ by $xy_i-d_{i-1}y_{i-1}$. Each edge energy dominates $c\eta(y_i^2+y_{i+1}^2)$ since $D/n=o(\eta)$. Starting with $E_{k-1}=O(1)$, all earlier energies are at most this value by monotonicity. Later ones cost at most $1+C/(n\eta)$ per step since the squared edge differences are $O(1/n)$. Hence $\|y\|_2^2\ll D/\eta$. By locality, $(A^j y)_i=x^j y_i$ at $i=k-1,k$ through $j=D$. Therefore $\langle y,Q(A)v\rangle=Q(x)$ and Cauchy–Schwarz proves (6).

## Upper bound even when a root approaches a pole

The two-pole proof of [a27, §2](../a27/law.md) requires the base to be nonzero near both poles. To arrange this, remove the smallest zero $\xi$ of $R$ by writing
$$
 \ell(t)=\frac{t-\xi}{1-\xi},\qquad
 \widetilde F=F/\ell^2,\qquad \widetilde Q=\ell^2 Q .
$$
All remaining zeros of $R$ interlace the zeros of $H_k$ up to endpoint coincidences and at most one omitted root. For $0<u<1$ there is exactly one root in each gap of $H_k$ and one below its smallest root, by partial fractions. For $u=0,1$ use the zeros of $H_k,H_{k-1}$ directly. Thus the remaining zeros lie in $[-x_k,x_k]$, and for any smooth function on a fixed slightly larger compact subinterval of $(-1,1)$ their sum of function values differs from the sum over zeros of $H_k$ by at most a constant times the supremum and total variation. This follows by matching along the disjoint gaps. Apply this to $\log((1-x)/(1+x))$ and to $1/(1-x)-1/(1+x)$, whose sums over the symmetric roots of $H_k$ vanish. Accounting also for the removed factor $t-s$ gives
$$
 |\widetilde F(-1)|\asymp\widetilde F(1),\qquad
 \widetilde U(1)+\widetilde U(-1)=O(1),\qquad
 \widetilde U=\widetilde F'/\widetilde F.
$$
Both $\widetilde U$ and its first derivative are $O(n)$ on fixed complex disks about the poles by summing over the zeros.

These are precisely the base estimates used in that two-pole proof. Its moment distribution is defined by the unchanged polynomial $J$ and it needs no sign on the coefficients of $\widetilde F$. With $\rho=\sqrt{(D+2)/n}$, it gives $|\widetilde Q(e+z)|\le e^{O(D)}Q(1)$ when $e=\pm1$ and $|z|\le2\rho$. At either center take one of the circles of radius $\rho,2\rho$ staying at least $\rho/2$ from $\xi$. There $|\ell|\gg\rho$, using $|t-\xi|\gg1-\xi$ directly if $\xi<-3$. The maximum principle gives
$$
 |Q(e+z)|\le \rho^{-2} e^{O(D)}Q(1),\qquad |z|\le\rho. \tag{7}
$$

Normalize $\|Q\|_{[-r,r]}=1$. Set $r'=\sigma-\eta/2$, $b=(1+\sigma)/2$. By (2) and the sign condition $Q\ge0$ on $[-1,r']$. Chebyshev extrapolation gives $\|Q\|_{[-1,1]}\le e^{O(D)}$, so (4) and Markov's derivative bound yield $[J]_0\le h_ke^{O(D)}$. Suppose the gain exceeds
$$
 (\kappa+C_1\eta)DT+C_2 D+T
$$
with fixed large constants chosen in this order. Then $Q(1)\le e^{O(D)}\exp(-(\kappa+C_1\eta)DT-C_2D-T)$. Use
$$
 a=\operatorname{arcosh}(1/r),\quad v=e^{-a},\quad
 G(z)=z^D Q(r(z+z^{-1})/2),\quad B(z)=\frac{z^2-v^2}{1-v^2 z^2},
 \quad m_*=2(\kappa+C_1\eta)D .
$$
In the unit disk remove the disks of radius $c_0\rho$ about $\pm v$ for small fixed $c_0$. Their circles map into the disks of (7) and $|B|\gg\rho$ there. Thus $|G|\le |B|^{m_*}$ on the inner boundaries by (7), since $\rho^{-2}\le e^T$ and $C_2$ can absorb all $e^{O(D)}$ factors. The outer boundary satisfies the same estimate by normalization. Apply the maximum principle to $\log|G|-m_*\log|B|$.

For $r\le |t|=r\cosh y\le b$ take $z=\operatorname{sign}(t)e^{-y}$. These points avoid the removed disks. Hence
$$
 |Q(t)|\le e^{Dy}\left(\frac{\sinh(a-y)}{\sinh(a+y)}\right)^{m_*}
 \le \exp\big((D-2m_*/\sqrt{1-r^2})y\big).
$$
The second bound follows by convexity of $\coth$ on positive arguments after logarithmic differentiation. Since $\sqrt{1-r^2}=4\kappa+O(\eta)$, the exponent is at most $-C_3D\eta y$ for arbitrarily large fixed $C_3$ by choosing $C_1$ sufficiently large. Thus $|Q|\le1$ on $[-b,b]$ and $|Q|\le D^{-20}$ on $r'\le |t|\le b$, using $y\gg\sqrt\eta$ there and $D\eta^{3/2}\ge\log D$.

Now (6) and (5) imply
$$
 \int_{-b}^{r'} Q R^2\,d\nu\ge\int_{-b}^{r'} Q^2 R^2\,d\nu\gg (\eta/D) h_k .
$$
Indeed the excluded mass in the square integral is $O((D^{-40}+e^{-cn+O(D)})h_k)$. In (4) the $Q(t)$ term on $[-1,r']$ therefore contributes at most $-c(\eta/D)h_k$. The $Q(s)$ terms there and outside the integral cost $O(D^{-20}h_k/\eta)$ by (2). The integral over $[r',b]$ costs $O(D^{-18}h_k)$ by Markov's derivative bound, and $[b,1]$ is negligible by (5). This contradicts $[J]_0>0$. As $T\le D\eta T$ for large $D$, the upper bound follows.

## A common multiplier attaining the lower bound

Choose a sufficiently large fixed $B_0$ and let
$$
 m=\left\lfloor\frac{D-5}{4(1+2g+B_0\eta)}\right\rfloor,\quad
 j=\lceil(2g+B_0\eta)m\rceil,\quad
 \tau=j/m-2g,\quad M=2m,\quad N=2(m+j).
$$
Then $2N+1\le D$, $m=\kappa D+O(D\eta)$ and $\tau\sim B_0\eta$. We construct
$$
 p_0(x)=(1-x)^m\prod_{i=1}^j(x-y_i),\quad
 q=p_0^2,\quad
 Q(t)=(1+t)\big(q(t^2)+\varepsilon\big),\quad
 \varepsilon=C^N (N/n)^m. \tag{8}
$$
Here $C>0$ is a sufficiently large fixed constant. The extra factor $1+t$ makes (3) available even for a single harmonic.

### Choosing roots

Take $b_0=S-c_0\tau$ with $c_0>0$ sufficiently small. Put
$$
 w(x)=1+j/m-\frac{\sqrt{1-b_0}}{1-x},\qquad
 d\omega(y)=\frac{w(y)}{\pi\sqrt{y(b_0-y)}}\,dy\quad(0<y<b_0).
$$
Since $1+2g=1/\sqrt{1-S}$, we have $w\ge\tau/2$ on $[0,S+c_0\tau]$ by decreasing $c_0$ uniformly on the compact range. By the [potential computation in a23](../a23/degree.md), $\omega$ has mass $j/m$ and
$$
 V(x)=\log(1-x)+\int\log|x-y|\,d\omega(y)
$$
is constant on $[0,b_0]$ with derivative $w(x)/\sqrt{x(x-b_0)}$ for $b_0<x\le S+c_0\tau$. In particular $V'\gg\sqrt\tau$ on $I=[S-c_0\tau/2,S+c_0\tau/2]$. Also $V$ is bounded below there uniformly since every interval of length $a$ has mass $O(\sqrt a)$ and $S$ stays in a compact subinterval of $(0,1)$.

Take one point $y_i$ per consecutive interval of mass $1/m$. The quadrature error against a function of bounded variation is at most its variation divided by $m$. Applying this to $\max(-4\log m,\log|x-y|)$ and integrating the discarded logarithmic tail using the interval mass bound gives
$$
 \frac1m\log|p_0(x)|\le V(x)+O(\log m/m)\quad(0\le x\le S+c_0\tau/2).
$$
On $I$ the bound is two-sided since no clipping occurs. There the derivative error is $O(1/(m\tau))$ by the variation of $1/(x-y)$. By (2), $|s^2-S|=O(n^{-2/3})=o(\tau)$. The potential gap between $s^2$ and the left endpoint of $I$ is $\gg\tau^{3/2}$. As $m\tau^{3/2}\gg B_0^{3/2}\log D$, we can choose $B_0$ so the errors are smaller than this gap and $p_0$ is positive and increasing on $I$. Consequently, putting $b_1=\sqrt{S+c_0\tau/2}$,
$$
 q(s^2)\ge e^{-O(D)},\quad
 q(t^2)\le q(s^2)\ (|t|\le s),\quad
 q(t^2)\ge q(s^2)\ (s\le t\le b_1). \tag{9}
$$
In particular all $y_i$ are below $s^2$ by $\gg\tau$.

### Low harmonic indices

Write $F_1=(1+t)F$. For $l\le\delta_0 n$ with $\delta_0$ fixed sufficiently small we have
$$
 |G_l(t)|\le G_l(s)\quad(|t|\le s),\qquad
 G_l(t)\ge G_l(s)>0\quad (s\le t\le1).
$$
The proof in [a27, §6](../a27/law.md) is uniform here. In detail take $r_0$ strictly between a uniform upper bound for the largest roots at degrees through $\delta_0 n$ and a uniform lower bound for $s$. For $l>0$ the function $G_l^2+(1-t^2)(G_l')^2/(l(l+n-2))$ is increasing on $[0,1]$ by the differential equation. Since the root gap gives $G_l'(r_0)/G_l(r_0)=O(l)$, we get $|G_l(t)|\le C G_l(r_0)$ for $|t|\le r_0$. Factoring over the roots gives $G_l(r_0)/G_l(s)\le c^l$ with $c<1$. The finitely many remaining positive degrees use uniform convergence to $t^l$ and monotonicity on $[r_0,1]$. Degree zero is immediate.

Set $f(t)=q(t^2)G_l(t)$. Use (4) with $F_1$ and $(1+t)R^2$ in place of $F$ and $R^2$. The integral on $[-s,s]$ is nonnegative by (9). For $s\le t\le1$, pairing opposite signs gives integrand
$$
 (1+t)R(t)^2\frac{f(t)-f(s)}{t-s}
 -(1-t)R(-t)^2\frac{(-1)^l f(t)-f(s)}{t+s}.
$$
For $t\ge x_k$ we have $R(t)^2\ge R(-t)^2$ by nonnegativity of both harmonics. Thus the pair contributes nonnegatively on $[x_k,b_1]$. On $[b_1,1]$ its negative part is at most $2R(t)^2 f(s)/(t-s)$ for either parity. Its integral is $o(h_k f(s))$ by (5) since $b_1-s\gg\tau$, $n\tau^2\gg D$ and $1/\tau=O(D)$.

On $[s,x_k]$ only the reflected term for even $l$ can cost anything. There $(\log f)'=O(D/\tau+l)$ by the root gaps, so (2) bounds the integrated loss by $O(h_k f(s)(D/\tau+l)/n)$ with constants independent of $l\le\delta_0 n$. Since $D/(n\tau)=o(1)$, (3) gives for sufficiently small fixed $\delta>0$
$$
 [q(t^2)F_1]_l\gg h_k f(s)\qquad(0\le l\le\delta n). \tag{10}
$$

### All other indices

We give details about uniformity in applying [a27, §§7–9](../a27/law.md). We establish nonnegativity of $[(q(t^2)+\varepsilon)F]_l$ for $l/n\ge\delta/2$, so multiplication by $1+t$ gives the needed signs beyond (10).

At the upper end put $P(x)=(q(x)-q(s^2))/(x-s^2)$. The identity
$$
 q(t^2)F=q(s^2)F+(t+s)P(t^2)R^2
$$
allows use of the moving output index of §8. The nonnegative factor decomposition there requires only that $M$ be even and all $y_i<s^2$. Pairing the initial $M$ identical roots at one in the telescoped divided difference gives the factor $x+s^2-2$ with nonnegative remaining constant factors. All resulting shifts of $x$ lie in $[0,2]$. In (15) there the right product ratio tends uniformly to zero as the center approaches $2g$ and the limiting left-step weight stays bounded below uniformly for $g$ in the given compact set. Thus the row sums in that recurrence are uniformly positive on a fixed neighborhood of $2g$, with uniformly bounded analytic weights, since $N/n=o(1)$. The first block of §7 proves the upper-end signs for some fixed width $\delta_1>0$. This proof applies separately to the three products of $H_k,H_{k-1}$, so arbitrary weights in $R$ are allowed.

In the interior $\delta/2\le l/n\le 2g-\delta_1$, enlarge the interval by halving both margins. The formula for $W-S$ in §9 has a uniform positive lower bound there. The coefficients of the conjugate of multiplication by $t^2$ have uniform analytic bounds on sufficiently small fixed disks for input indices $i,j'$ with $i/n,j'/n$ sufficiently close to $g$, by the rational ratio (21) in [a06](../a06/explicit.md). The first block in §7 for all factors $t^2-y_i$ therefore has row sums uniformly positive even though $y_i$ can approach $S$. The last block consists of $M$ copies of $1-t^2$. The two-block inequality gives
$$
 [q(t^2)H_iH_{j'}]_l\ge -C_1^N (N/n)^m [H_iH_{j'}]_l
$$
with fixed $C_1$.

For clarity, truncate $p=\sum_{a=1}^k a_a H_{k-a}$ after $d=\lfloor\alpha n\rfloor$ terms for small fixed $\alpha>0$, obtaining $p_*$ and $F_*=Rp_*$. In [the truncation argument](../a06/exponential.md) the product ratio and the bound on coefficient growth are uniform on the enlarged intervals. Indeed put $r_* = \sqrt{g/(1+g)}$. The limiting ratio decreasing the second input by two in (5) of [a06](../a06/powers.md), divided by $r_*^2$, is strictly below one on the compact range. For small fixed $c>0$ the actual ratio is at most $(1-c)r_*^2$ when the inputs are close enough to $g$. Also $a_j\ll ((1+c/4)/r_*)^j$ through $d+1$ after decreasing $\alpha$. This follows by rescaling $a_j$ by $r_*^j$. The homogeneous recurrence matrices for $j\ge2$ then lie uniformly close to the single matrix with first row $(2,-1)$ and second row $(1,0)$. A fixed rescaling of its Jordan basis gives a norm strictly below $1+c/4$. The initial coefficients are bounded uniformly.

The modification needed for weights near $u=1$ is to take the starting products with second input $k-2$ or $k-3$. Indeed for fixed $j=1,2,3$ the recurrence gives
$$
 a_j=\frac{j(1-u)+(j-1)r_*u}{(\sigma/2)r_*^j}+o(1),
$$
uniformly by (2). Both $a_2,a_3$ are bounded below. For comparison with $[F]_l$ take the first input having weight at least $1/2$ in $R$, and either second input according to parity. The two residual entries of $R-(t-s)p_*$ at $k-d,k-d-1$ have modulus $O(((1+c/4)/r_*)^d)$. Pairing with either input of $R$ and iterating the product ratio from $k-2$ or $k-3$ saves a factor at most $((1-c)r_*^2)^{(d-3)/2}$. The net cost is $e^{-c' n}$ up to fixed factors. Comparing any starting product across at most $2N+1$ output shifts costs $e^{O(N)}$ relative to $[F]_l$, by cancellation in the triple integral on the enlarged interval. The absolute coefficient sum of $P$ is at most $N2^N$ by the divided difference and the root locations. Thus
$$
 q(t^2)F=q(t^2)F_*+q(s^2)(F-F_*)+
     P(t^2)(t+s)R\big(R-(t-s)p_*\big)
$$
has last term bounded in modulus at row $l$ by $e^{-c'n+O(N)}[F]_l$. The middle term has nonnegative coefficients. Applying the product estimate to the first term and taking $C$ in (8) sufficiently large proves the required signs, since $N\log(n/N)=o(n)$.

All these constants are independent of $u$. In particular (8) is a common multiplier at the given $n,k,D$. It is nonnegative on $[-1,1]$ and $s\ge s_0$, so $J=QF$ has the required sign. By (9)–(10),
$$
 [J]_0\gg h_k e^{-O(D)},\qquad J(1)=2\varepsilon F(1).
$$
The gain is at least $m\log(n/N)-O(D)\ge \kappa DT-O(D+D\eta T)$. Together with the upper bound this proves (1).
