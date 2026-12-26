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
