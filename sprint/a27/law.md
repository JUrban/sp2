# Sharp gain from a growing sublinear multiplier degree

This extends [a23's fixed-degree theorem](../a23/degree.md) to simultaneous growth of the degree and dimension. It uses the two endpoint ideas in [the obstruction proof](../a23/limits.md) and a version of [a06's analytic estimate](../a06/exponential.md). The conclusion concerns **only** the specified base polynomial.

Fix $k/n\to g>0$ and use the exact notation of [powers.md](../a06/powers.md),
$$
 u=\sqrt{(1+g)/g},\quad R=H_k+uH_{k-1},\quad
 s=\text{largest zero of }R,\qquad F=R^2/(t-s),\qquad
 \sigma=\frac{2\sqrt{g(1+g)}}{1+2g},\quad S=\sigma^2.
$$
Write $s_0$ for the largest zero of $K_{k-1}$, $K=K_{k-1}(1)$. For a real multiplier $Q$ require $J=QF$ to have nonnegative harmonic coefficients, $[J]_0>0$, and $J\le0$ on $[-1,s_0]$. Define the best natural logarithmic gain at degree budget $D$ by
$$
 L_n(D)=\sup_{\deg Q\le D}\log\frac{K[J]_0}{J(1)}
$$
over qualifying multipliers. This is finite since $1\le J(1)/[J]_0$.

**Theorem.** For every integer sequence $D\to\infty$ with $D=o(n)$,
$$
 \boxed{\displaystyle
 \frac{L_n(D)}{D\log(n/D)}\ \longrightarrow\
 \frac{\sqrt{1-S}}4=\frac1{4(1+2g)}.} \tag{1}
$$
This includes arbitrarily slow divergence. Consequently, taking $D=\lfloor\delta n\rfloor$ and normalizing by $\delta n\log(1/\delta)$, the upper and lower limits in $n$ both tend to the same constant as $\delta\downarrow0$. This last assertion follows by diagonal selection. In particular for every $c<1/(4(1+2g))$ and all sufficiently small fixed $\delta>0$ the construction gives an eventual gain of at least $c\delta\log(1/\delta)$ per dimension. For a numerical gain at specified angles see [the separate construction](window.md).

## 1. Preliminaries

Use normalized spherical coordinate measure $d\nu$, $H_l=h_lG_l$ and $[f]_l=\int f G_l\,d\nu$. The following properties are proved in [the fixed powers argument](../a06/powers.md) and [the root estimates](../a23/limits.md).
$$
 s_0<s,\quad s_0,s\to\sigma,\quad
 K\asymp h_k,\quad F(1)\asymp |F(-1)|\asymp h_k^2,\quad
 [F]_0\asymp h_k,\quad \int R^2\,d\nu\asymp h_k.
$$
The polynomial $F$ has nonnegative coefficients in the $H$ basis, and all its zeros are a fixed distance from $\pm1$. In fixed small complex disks there, $U=F'/F$ satisfies $U,U'=O(n)$ and $-U(-1)=U(1)+O(1)$. Throughout we use the exact identity
$$
 [fF]_0=f(s)[F]_0+\int\frac{f(t)-f(s)}{t-s}R(t)^2\,d\nu(t). \tag{2}
$$

For every fixed $\sigma<b<1$ there is $c_b>0$ with
$$
 \int_{|t|\ge b} R^2\,d\nu \ll e^{-c_b n} h_k. \tag{3}
$$
Indeed in the orthonormal basis the multiplication matrix for $t$ has zero diagonal and off-diagonal entries tending to $\sqrt{x(1+x)}/(1+2x)$ along $i/n\to x$. Choose small fixed $\eta>0$. Through index $k+2\lfloor\eta n\rfloor+1$ the row sums are bounded by some $b'<b$ for large $n$. Therefore the $2\lfloor\eta n\rfloor$ moment of $R^2$ is at most $(b')^{2\lfloor\eta n\rfloor}\int R^2\,d\nu$, by truncating the symmetric matrix there. This gives (3).

## 2. A uniform complex bound at both poles

Let $\rho=\sqrt{D/n}$. For any qualifying $Q$ one has $Q(1)>0$ and
$$
 \sup_{|z|\le2,\ e=\pm1}|Q(e+\rho z)|\le e^{O(D)}Q(1). \tag{4}
$$
Only the harmonic coefficient condition is needed for this estimate.

Set $\mathcal L=t\partial_t-(1-t^2)\partial_t^2/(n-1)$ and $\mathcal A=(\mathcal L-U(1))/\sqrt{nD}$. Since $\mathcal A H_l=x_l H_l$ for real $x_l$, the distribution assigning mass $h_l[J]_l/J(1)$ to $x_l$ satisfies
$$
 \mathbb E X^j=(\mathcal A^j J)(1)/J(1),\qquad
 |(\mathcal A^j J)(-1)|/J(1)\le\mathbb E |X|^j .
$$
For each $e=\pm1$ work at $t=e+\rho z$. Write $q_e(z)=Q(t)/Q(1)$ and
$$
 M=\max_{e,|z|\le2}|q_e(z)|\ge1.
$$
The conjugate $T_e=F^{-1}\mathcal A F$ acting in $z$ is $a\partial_z^2+b\partial_z+c$ with
$$
\begin{aligned}
 a&=-\frac{1-t^2}{(n-1)\rho^2\sqrt{nD}},\\
 b&=\frac{t-2(1-t^2)U/(n-1)}{\rho\sqrt{nD}},\\
 c&=\frac{tU-U(1)-(1-t^2)(U'+U^2)/(n-1)}{\sqrt{nD}} .
\end{aligned}
$$
Uniformly on $|z|\le3$,
$$
 |a|\ll (nD)^{-1},\qquad |b|\ll D^{-1},\qquad |c|\ll1,
$$
by the endpoint estimates and $\rho\sqrt{nD}=D$. Therefore each application costs at most a fixed factor in supremum norm on decreasing the radius by $1/(2D)$, by the Cauchy estimates. Iterating at $e=1$ gives $\mathbb E X^{2j}\le C^{2j}M$ for $0\le j\le D$. By Cauchy–Schwarz, for both signs
$$
 |(T_e^j q_e)(0)|\le C^{j+1}\sqrt M,\qquad 0\le j\le D
$$
after increasing $C$, since $F(1)/|F(-1)|=O(1)$.

Here is the quantitative triangular inversion. Write $v_{j,m}=(T_e^j q_e)^{(m)}(0)$. For $j+m\le D$,
$$
 |v_{j,m}|\le C^{j+1}(B D)^m\sqrt M \tag{5}
$$
with a fixed large $B$. Induct in $m$ simultaneously in $j$, the case $m=0$ having just been proved. In $v_{j+1,m}$ the highest derivative $v_{j,m+1}$ has coefficient
$$
 b(0)+ma'(0)=\frac eD\left(1+\frac{2m}{n-1}\right)
$$
since $a(0)=0$. Under (5) through order $m$, the remaining terms together cost at most $C_1 C^{j+1}(BD)^m\sqrt M$, with $C_1$ independent of $B\ge1$. Indeed the terms from the $r$th derivative of $a$, $r\ge2$, cost relative to this scale at most
$$
 C_2\, 3^{-r} m^r(BD)^{2-r}/(nD)\le C_2\,3^{-r}.
$$
For $b$ use $r\ge1$ and $(BD)^{1-r}/D$ in place of $(BD)^{2-r}/(nD)$, and for $c$ use $r\ge0$ and $(BD)^{-r}$. These follow from the radius-three bounds by Cauchy's inequality and the product rule. Solving for $v_{j,m+1}$ proves (5) with $B>C+C_1$. Taking $j=0$ and using the finite Taylor expansions gives $M\le C e^{2BD}\sqrt M$, proving (4).

## 3. Lower mass on small intervals

For every fixed $0<r<\sigma$ and every subinterval $I\subset[-r,r]$ of length $\ell>0$,
$$
 \int_I R^2\,d\nu\ \gg_r\ h_k\,\ell^3. \tag{6}
$$
The constant may also depend on $g$. Here even intervals shorter than $1/n$ are allowed.

To prove this, write $d\nu=c_n(1-t^2)^{(n-3)/2}dt$ and set
$$
 Y=(c_n/h_k)^{1/2}(1-t^2)^{(n-1)/4}H_k(t).
$$
The differential equation becomes $Y''+n^2 q_n Y=0$ with
$$
 n^2 q_n=\frac{k(k+n-2)}{1-t^2}
  +\frac{2(n-1)(1+t^2)-(n-1)^2t^2}{4(1-t^2)^2}.
$$
The limit of $q_n$ is positive on $[-r,r]$ and the first derivatives are bounded. The energy $q_nY^2+(Y'/n)^2$ is thus comparable throughout to its value $E$ at zero, since its derivative is $q_n'Y^2$. Also $E\gg1$. In fact $H_k^2 d\nu/h_k$ tends weakly to the arcsine probability measure on $[-\sigma,\sigma]$. Each fixed moment is the diagonal entry at $k$ of a fixed power of the orthonormal multiplication matrix. Its limiting value is the constant Laurent coefficient of $(\sigma(z+1/z)/2)^j$ for moment $j$. Polynomial approximation on the common compact support gives weak convergence. Hence the mass of $[-r,r]$ stays bounded below, and that mass is $\int_{-r}^r Y^2/(1-t^2)\,dt$.

Replacing $H_k$ by $R$ in $Y$ gives $Z=aY+bY'/n$, where, by the Gegenbauer lowering formula,
$$
 \lambda=(n-2)/2,\quad C_k=(k+n-3)(\lambda+k)/(\lambda+k-1),\quad
 a=1+\frac{u(k+(n-1)/2)t}{C_k},\quad b=\frac{un(1-t^2)}{C_k}.
$$
The map $(Y,Y'/n)\mapsto(Z,Z'/n)$ has determinant $a^2+b^2q_n+O(1/n)$, bounded below since $b$ is bounded below. Thus $Z^2+(Z'/n)^2\asymp E$ and $|Z''|\ll n^2\sqrt E$ by the equation. For $\ell\le c/n$ with small fixed $c$, at the midpoint either $|Z|\gg\sqrt E$ or $|Z'|\gg n\sqrt E$, and the corresponding bound persists throughout the interval. In the first case $\int_I Z^2\gg E\ell$. In the second case $\int_I Z^2\gg n^2 E\ell^3$ by integrating squared differences over pairs of points. For larger intervals partition into intervals of lengths between $c/(2n)$ and $c/n$, to obtain $\int_I Z^2\gg E\ell$. Since $R^2 d\nu/h_k=Z^2\,dt/(1-t^2)$ this proves (6).

## 4. Upper bound on the possible gain

Suppose along a subsequence the gain is at least $c D\log(n/D)$ for some $c>\sqrt{1-S}/4$. Choose
$$
 \sqrt{1-S}/4 < c'<c,\qquad
 0<r<r'<\sigma<b<1,\qquad 4c'>\sqrt{1-r^2}.
$$
Normalize $\|Q\|_{[-r,r]}=1$. Then $Q\ge0$ on $[-1,r']$ by the sign condition and continuity. The polynomial norm on $[-1,1]$ is bounded by $e^{O(D)}$ by Chebyshev extrapolation. Thus $[J]_0\le e^{O(D)}h_k$ by (2) and Markov's inequality. Our gain assumption gives
$$
 Q(1)\le\exp\big(-cD\log(n/D)+O(D)\big). \tag{7}
$$

Adapt the disk argument of [a23](../a23/degree.md). Put $a=\operatorname{arcosh}(1/r)$, $v=e^{-a}$ and
$$
 G(z)=z^D Q\big(r(z+z^{-1})/2\big),\qquad
 B(z)=\frac{z^2-v^2}{1-v^2 z^2}.
$$
Both have modulus at most one on the unit circle, with equality for $B$. Remove disks of radii $c_0\rho$ about $\pm v$ for sufficiently small fixed $c_0>0$, with $\rho=\sqrt{D/n}$ as before. The inner boundaries map into $|t\mp1|\le2\rho$ respectively and $|B|\gg\rho$ there. Thus (4) and (7) imply $|G|\le |B|^{2c'D}$ on the inner boundaries. The inequality holds throughout the remaining domain by the maximum principle applied to $\log|G|-2c'D\log|B|$.

Put $t=r\cosh y\in[r',b]$ and $z=e^{-y}$, outside both removed disks for large $n$. We get
$$
 |Q(t)|\le e^{Dy}
  \left(\frac{\sinh(a-y)}{\sinh(a+y)}\right)^{2c'D}\le e^{-c_1D}
$$
for a constant $c_1>0$. Indeed the logarithmic derivative of the ratio is $-\coth(a-y)-\coth(a+y)\le-2/\sqrt{1-r^2}$ and $y$ is bounded below by a positive constant.

In (2) with $f=Q$, the first term divided by $h_k$ is $O(e^{-c_1D})$. The integral on $[r',b]$ after the same division is $O(D^2e^{-c_1D})$ by Markov's inequality, and on $[b,1]$ is exponentially small in $n$ by (3) and $D=o(n)$. On $[-1,r']$ the term with $Q(s)$ costs $O(e^{-c_1D})$, and the remaining integrand is nonpositive. By the normalization and Markov's inequality $Q\ge1/2$ on an interval in $[-r,r]$ of length $\gg D^{-2}$. Its contribution is at most $-c_2 D^{-6}$ by (6). This contradicts $[J]_0>0$ and proves the upper bound in (1).

## 5. Multipliers attaining the limit

Fix any $\eta>0$. By the [potential construction in a23](../a23/degree.md#upper-bound-via-real-roots-below-the-endpoint) choose **fixed** integers $m_0\ge1,j_0\ge0$, with $j_0/m_0<2g+\eta$, and $0\le y_i<S$, such that
$$
 p(x)=(1-x)^{m_0}\prod_{i=1}^{j_0}(x-y_i)
$$
has $|p|$ strictly maximized at $S$ on $[0,S]$, and $p(S),p'(S)>0$. Specifically, use $\delta=2g+\eta/2$ there and choose $m_0$ sufficiently large. The proof gives strict positivity and strict increase in a fixed neighborhood of $S$. We keep $p$ fixed as $n$ tends to infinity.

Set
$$
 m=\left\lfloor\frac{D}{4(m_0+j_0)}\right\rfloor,\quad
 q=p^{2m},\quad M=2m_0m,\quad N=2(m_0+j_0)m=\deg q.
$$
I show that a multiplier
$$
 Q(t)=q(t^2)+\varepsilon,\qquad
 \varepsilon=C^N (N/n)^{M/2} \tag{8}
$$
works for some fixed $C>0$. The degree is $2N\le D$. In particular $Q\ge0$ everywhere, so the sign condition holds. The proof will give $[QF]_0\gg q(s^2)h_k\ge e^{-O(N)}h_k$. Since $Q(1)=\varepsilon$, the resulting gain is at least
$$
 \frac M2\log(n/N)-O(N).
$$
After division by $D\log(n/D)$ the lower limit is at least $1/(4(1+j_0/m_0))$. Letting $\eta$ decrease to zero proves (1).

## 6. Low indices for (8)

Choose $\sigma<b<1$ so close to $\sigma$ that for all large $n$,
$$
 q(t^2)\le q(s^2)\quad (|t|\le s),\qquad
 q(t^2)\ge q(s^2)\quad (s\le t\le b).
$$
This follows from strict maximality, local monotonicity and $s\to\sigma$. For some fixed sufficiently small $\delta>0$ and all $0\le l\le\delta n$,
$$
 |G_l(t)|\le G_l(s)\quad(|t|\le s),\qquad
 G_l(t)\ge G_l(s)>0\quad(s\le t\le1). \tag{9}
$$
To justify the first inequality choose $r\in(0,\sigma)$ strictly above all the largest zeros for $1\le l\le gn/2$ with a uniform gap, by interlacing and the root limit. On $[r,s]$, $G_l$ is positive and increasing. On $[-r,r]$ the differential equation gives $|G_l(t)|\le C G_l(r)$ as in [the low-index calculation](window.md#low-indices-by-a-one-sided-integral). By factoring over the zeros, $G_l(r)/G_l(s)\le c^l$ with some $c<1$. This suffices for all sufficiently large $l$. For each of the remaining positive degrees use $G_l(t)\to t^l$ uniformly. The case $l=0$ is trivial.

Apply (2) to $f(t)=q(t^2)G_l(t)$. The resulting left side is $[q(t^2)F]_l$. The integral on $[-s,s]$ is nonnegative by (9). For $s\le t\le1$ pair $t$ with $-t$. The paired integrand without $d\nu$ is
$$
 \frac{f(t)-f(s)}{t-s}R(t)^2
    -\frac{(-1)^l f(t)-f(s)}{t+s}R(-t)^2. \tag{10}
$$
For $s\le t\le b$, $f(t)\ge f(s)$. For odd $l$ (10) is then nonnegative. For even $l$ it is also nonnegative when $t\ge x_k$, the largest zero of $H_k$, since $R(t)^2\ge R(-t)^2$ there by nonnegativity of both harmonics. For $b\le t\le1$ the same comparison and $f(t)\ge0$ give a lower bound $-f(s)R(t)^2/(t-s)$ for both parities, hence a negligible cost by (3).

It remains to bound the possible loss for even $l$ on $[s,x_k]$. Here $x_k-s=O(1/n)$. Indeed $H_{k-1}/H_k$ has only positive residues, by interlacing, and by the lowering identity the residue at $x_k$ is $(1-x_k^2)/C_k=O(1/n)$ with $C_k$ as in §3. Only this top pole contributes negatively at $s$, where the ratio equals $-1/u$. This proves the claimed distance bound. On $[s,b]$ the logarithmic derivative of $f$ is $O(N+l)$ by the fixed root gaps. Thus
$$
 0\le f(t)-f(s)\ll f(s)(N+l)/n,\qquad s\le t\le x_k
$$
with constants independent of $\delta\le g/2$. Only the second term of (10) can cost anything on this interval, and its integrated cost is $O(f(s)h_k(N+l)/n)$. Choose $\delta$ sufficiently small and use $N=o(n)$. The first term $f(s)[F]_0$ in (2) now gives
$$
 [q(t^2)F]_l\gg f(s)h_k\qquad(0\le l\le\delta n). \tag{11}
$$
This includes the required constant term.

## 7. A local analytic estimate with a shrinking threshold

Here is the analytic tool needed for both other regions. Work in a fixed complex neighborhood of real centers in a compact interval with uniformly bounded analytic functions $v_j,w_{j,a}$, real-valued on the real axis and allowed to depend on $n$. Let $h=2/n$ and apply at most $N=o(n)$ operators
$$
 U_j f=v_j f+\sum_a w_{j,a}\big(f(\cdot+a h)-f\big)
$$
where the offsets belong to a fixed finite set $A$ of integers. Start with 1. When $v_j(z)\ge c>0$ throughout a first block at the real center $z$, all iterates at that center stay positive. For a subsequent block of even length $M\le N$ consisting of copies of a single operator $U$ (row sum $v$), the final value at $z$ is bounded below by
$$
 -C^N (N/n)^{M/2}. \tag{12}
$$
All constants here are uniform. The first block may be empty.

For clarity, use the Taylor norm and shift inequality of [the analytic proof](../a06/exponential.md). Put $a_0=\max(\{1\}\cup\{|a|:a\in A\})$, and decrease the radius from $r$ to $r'=r-Bh\ge0$ at one iteration, $B\ge a_0$. Shift differences cost at most $(a_0/B)(|f|_r-|f|_{r'})$. Track
$$
 D_a=f(\cdot+a h)/f-1,\qquad S_f(r)=\sum_{a\in A}|D_a|_r,\qquad
 H=v_j+\sum_a w_{j,a}D_a.
$$
Then $U_j f=H f$ and the new ratio minus one equals
$$
 D_a+(1+D_a)\frac{H(\cdot+a h)-H}{H}.
$$
If $S_f(r)\le1$ and $H$ has inverse norm at most $I$ at radius $r$, then
$$
 S_{U_j f}(r')\le S_f(r')+C_0 I\left(h+\frac{S_f(r)-S_f(r')}{B}\right).
 \tag{13}
$$
Indeed, the functions $v_j,w_{j,a}$ have uniformly bounded norms and derivative norms on all sufficiently small fixed disks by Cauchy's estimate. Their differences cost $O(h)$ with the shifted ratios bounded by one. For the unshifted weights times differences of ratios use the preceding shift inequality. This proves (13), with $C_0$ independent of $I,B$.

In the first block use a small fixed initial radius $r_0$ and a small fixed upper bound on $S_f$ to keep $H$ positive at $z$ and the inverse norm at most $2/c$ by the geometric series. Take $B$ fixed larger than $2C_0/c$ and $a_0$. By (13) the ratio sum stays $O(N/n)$, closing the induction starting from zero. The radius stays above $r_0/2$. The final first-block norm is at most $C^N$ by multiplication by bounded factors. At each step the new ratios are analytic on the smaller disk by the displayed identity.

For the second block put $\theta=\sqrt{N/n}$, reset the initial radius to $\theta$, and take $B=1/(8\theta)$. The total radius loss is at most $\theta/4$. For a large fixed $L$ consider two cases. If $|v(z)|\le L\theta$, then each step costs at most $C_L\theta$ in norm by the derivative bounds on $v$ and the shift inequality. This proves (12). Otherwise keep $S_f(r)\le\theta$. The inverse norm of $H$ is at most $2/(L\theta)$ and its sign at $z$ is that of $v(z)$, since $|H-v(z)|_r=O(\theta)$ with a constant independent of $L$. In (13) the factor $C_0 I/B$ is then at most $16 C_0/L$. Taking $L$ large, the total increase in $S_f$ is at most $4 C_0\theta/L$, which preserves the assumed bound since the initial sum is $O(\theta^2)$. The even number of factors with common sign gives positivity, completing the proof of (12).

## 8. High indices without a high-degree correction

Write $B=T^2$ for the matrix of multiplication by $t^2$ and let $P(x)=(q(x)-q(s^2))/(x-s^2)$. We use
$$
 q(t^2)F=q(s^2)F+(t+s)P(t^2)R^2. \tag{14}
$$
The polynomial $P$ is a nonnegative linear combination of products of at most $N-1$ factors $x-a$ with $0\le a\le2$. Indeed $q$ is monic with $M$ roots at 1 and all other roots in $[0,S)$ bounded away from $S$. List those at 1 first as $a_1,\ldots,a_M$. Telescope the divided difference as
$$
 \sum_{i=1}^N \prod_{j<i}(x-a_j)\prod_{j>i}(s^2-a_j).
$$
For odd $i<M$ pair the terms $i,i+1$. The sum equals
$$
 (x-1)^{i-1}(x+s^2-2)\prod_{j>i+1}(s^2-a_j)
$$
with a positive constant product. The remaining terms after the first $M$ already have positive constant products.

Consider one of the three product sequences $b_l=[H_iH_j]_l$ in $R^2$, $i,j\in\{k,k-1\}$. Only the matching parity matters. Write $a_-(z),a_0(z),a_+(z)$ for the three weights of $B$ from (1) of [powers.md](../a06/powers.md), at $z=l/n$, and $\mathcal R(z)=b_{l+2}/b_l$ by [formula (21)](../a06/explicit.md). The latter is rational and analytic on a **fixed disk across the upper endpoint** $2g$. It converges there to a function vanishing at $2g$, and $\mathcal R((i+j)/n)=0$ exactly. Meanwhile $a_-$ tends at $2g$ to $(2g/(1+4g))^2>0$.

For a product of successive factors $B-\alpha_p I$ with $\alpha_p\in[0,2]$, denote the intermediate vectors by $V_p$, starting at $V_0=b$. Use a moving output index by defining
$$
 f_p(z)=(V_p)_{l+2p}/b_l,\qquad z=l/n.
$$
With $h=2/n$ and $y=z+(p+1)h$ the next value is
$$
 a_-(y)f_p(z)
 +(a_0(y)-\alpha_{p+1})\mathcal R(z)f_p(z+h)
 +a_+(y)\mathcal R(z)\mathcal R(z+h)f_p(z+2h).
 \tag{15}
$$
This recurrence starting from 1 defines the functions analytically even past the support. It gives the correct values through $l=i+j$, since the terms reaching nonexistent inputs have a zero ratio factor and $\deg V_p\le i+j+2p$ in the polynomial interpretation.

On a sufficiently small fixed neighborhood of $2g$, (15) has row sum bounded below by a strictly positive constant uniformly in $p\le N$, by $Nh=o(1)$ and smallness of $\mathcal R$. Hence the first block of §7 alone proves positivity at all such indices. Undoing the shift $2p=o(n)$ and allowing the extra shifts of $t+s$ shows that (14) has nonnegative coefficients for $l/n\ge2g-\delta$ with some fixed $\delta>0$, decreasing the earlier $\delta$ if necessary. Indices above the respective degrees give zero.

## 9. Interior and completion

For $l/n\in[\delta,2g-\delta]$, work with the enlarged interval $I=[\delta/2,2g-\delta/2]$. For $b_l=[H_iH_j]_l$ and $i/n,j/n$ sufficiently close to $g$, conjugate $B$ by $b$ on the matching parity. The resulting two shifted weights and row sum are uniformly analytic on a fixed neighborhood of $I$ by (21) in [explicit.md](../a06/explicit.md). At limiting degrees $g,g$ the row sum $W$ satisfies
$$
 W-S=\frac{z^2(1+z)^2}
 {(1+2g)^2(2g-z)(1+2g-z)(1+2g+z)(2+2g+z)}>0.
$$
Thus the conjugated factors $B-y_i I_{\rm id}$ from $q$ have a uniform positive lower bound on their row sums for inputs sufficiently close to $g$. Apply these factors first, followed by $M$ copies of the conjugate of $I_{\rm id}-B$. All shifts are $O(N/n)=o(1)$ in the scaled variable. Section 7 proves
$$
 [q(t^2)H_iH_j]_l\ge -C^N(N/n)^{M/2} b_l. \tag{16}
$$
Opposite parity gives zero.

Finally use the [truncation argument](../a06/exponential.md#completing-the-middle-range) on the same interval. Keep the top $\lfloor\alpha n\rfloor$ terms of $R/(t-s)$ for a sufficiently small fixed $\alpha>0$ and multiply by $R$ to obtain $F_*$. All its products qualify for (16), and $F-F_*$ has nonnegative coefficients. For precision, the identity is
$$
 q(t^2)F=q(t^2)F_*+q(s^2)(F-F_*)+
    P(t^2)\big((t+s)R^2-(t^2-s^2)F_*\big).
$$
The residual in parentheses equals $(t+s)R$ times the two-term remainder on multiplying the truncated quotient by $t-s$ and subtracting from $R$. By (20) of that argument, its product coefficients before the $t+s$ factor are bounded in absolute value by $e^{-c n}$ times a sum of the starting product coefficients with inputs $k,k-1$ on one side and $k-1,k-2$ on the other, for some $c>0$. The fixed small $\alpha$ ensures the needed exponential ratio throughout $I$. Transferring those starting products across at most $2N+1$ output shifts costs $e^{O(N)}$ relative to $[F]_l$, by cancellation in the triple product. Also the absolute coefficient sum of $P$ is at most $N 2^N$ by the divided difference and the roots of $q$. Thus the last term is $O(e^{-c n+O(N)})[F]_l$. This is negligible relative to $(N/n)^{M/2}[F]_l$ because $N\log(n/N)=o(n)$.

Using (16) termwise in $F_*$ and increasing $C$ in (8) proves the interior coefficient inequalities. Sections 6 and 8 give the ends, and (11) gives the promised constant term. This completes the proof of (1).
