# Limits of angular multipliers

Use the notation of [the fixed-power construction](../a06/powers.md), including $R=H_k+uH_{k-1}$, $p=R/(t-s)$, $F=Rp$, $k/n\to\gamma>0$ and $u=\sqrt{(1+\gamma)/\gamma}$. Write $K=K_{k-1}(1)$. For a real polynomial $Q$ suppose $J=QF$ has nonnegative Gegenbauer coefficients and $[J]_0>0$. Write $\mathcal B=J(1)/[J]_0$. A Delsarte code bound also requires the sign condition on $[-1,s_0]$, which is unnecessary for the following limitations.

**Results.** All estimates are for sufficiently large $n$.

1. For fixed $m,d\ge1$ and $Q(t)=(1-t^{2d})^{2m}+\varepsilon$ one has $\varepsilon\gg_{\gamma,m,d} n^{-m}$ and $\mathcal B\gg_{\gamma,m,d} n^{-m}K$. This matches the upper bound when $d$ is chosen as in the construction.
2. More generally, for **any** multiplier of fixed degree at most $D$, $\mathcal B\gg_{\gamma,D} n^{-\lfloor D/2\rfloor/2}K$. This is sharp for $D=4m$ when $\gamma$ is small enough depending on $m$, since then the audited proof works with $d=1$.
3. For any degree $D=o(n)$ and any multiplier, $\mathcal B\ge K\exp(-o(n))$.
4. For the specific powers in part 1, **allowing arbitrary positive integers $m=m(n),d=d(n)$**, one still has
$$
 \mathcal B\ge K\exp\!\left(-O_\gamma(n/\log n)\right).
$$

Thus neither a uniform estimate on the omitted constants nor a faster growth schedule for the two integers in this power family could give a strict exponential gain. These statements concern the quotient for this base polynomial, with the same $R,s$ for each chosen $k,n$. They impose no general limitation on Delsarte bounds.

## Root and norm estimates

Use the elementary estimates from [the audit](README.md),
$$
 F(1)\asymp h_k^2,\qquad K\asymp h_k,\qquad
 [F]_0=u a_1 h_{k-1}\asymp h_k,\qquad
 \int R^2\,d\mu=h_k+u^2 h_{k-1}\asymp h_k .
$$
For any polynomial $Q$ there is an exact rule
$$
 [QF]_0=Q(s)[F]_0+\int \frac{Q(t)-Q(s)}{t-s} R(t)^2\,d\mu(t). \tag{1}
$$
In particular at bounded degree a bound on all coefficients of $Q$ bounds $[QF]_0$ by the same order times $h_k$.

All zeros of $F$ are real and at a fixed positive distance from $\pm1$. The upper endpoint follows from $s\to\sigma<1$. For the lower one, the zeros of $H_k$ lie in $[-\sigma-o(1),\sigma+o(1)]$ by symmetry. The ratio $H_{k-1}/H_k$ has a partial fraction expansion with positive residues by interlacing. Their sum is bounded by the leading coefficient ratio $k/(n+2k-2)$. Consequently the ratio and all fixed derivatives are uniformly bounded on fixed small neighborhoods of both endpoints. At $-1$,
$$
 1+u H_{k-1}(-1)/H_k(-1)=1-u h_{k-1}/h_k \ \longrightarrow\ 1-\sqrt{\gamma/(1+\gamma)}>0.
$$
This rules out zeros on a fixed neighborhood and on $(-\infty,-1]$ by monotonicity of the partial fractions. It also gives $|F(-1)|\asymp F(1)$. On those neighborhoods all fixed derivatives of $F'/F$ are $O(n)$ by summing over the zeros. Moreover
$$
 \frac{F'}{F}=2\frac{H_k'}{H_k}+O(1)\quad\text{near the two endpoints},
 \qquad -F'(-1)/F(-1)=F'(1)/F(1)+O(1) . \tag{2}
$$

For later use,
$$
 \int p^2\,d\mu=a_1 h_{k-1}R'(s)/H_{k-1}(s)=O(nh_k). \tag{3}
$$
The equality follows from the kernel formula for $p$. In the Gegenbauer lowering relation
$$
 (1-t^2)H_i'(t)=-itH_i(t)
  +(i+2\lambda-1)\frac{\lambda+i}{\lambda+i-1}H_{i-1}(t)
$$
use $i=k,k-1$ and $t=s$. The ratios $H_k(s)/H_{k-1}(s)=-u$ and $H_{k-2}(s)/H_{k-1}(s)=O(1)$ from the recursion give the estimate since $1-s^2$ stays positive.

## Fixed degree and derivatives at the poles

For each fixed $j$, the following estimate is uniform over all $Q$ of degree at most a fixed $D$ with $J=QF$ as above.
$$
 |Q^{(j)}(\pm1)|\ll_{\gamma,D,j} Q(1)n^{j/2}. \tag{4}
$$
In fact the nonnegative coefficients and positive constant coefficient imply $Q(1)>0$. Set
$$
 \mathcal L=t\partial_t-\frac{1-t^2}{n-1}\partial_t^2,\qquad
 \tau=F'(1)/F(1),\qquad \mathcal A=(\mathcal L-\tau)/\sqrt n .
$$
The Gegenbauer equation gives $\mathcal A H_l=x_l H_l$ with $x_l=(l(l+n-2)/(n-1)-\tau)/\sqrt n$. The numbers
$$
 \mathbb P(X=x_l)=h_l[J]_l/J(1)
$$
define a probability distribution. In particular
$$
 \mathbb E X^j=(\mathcal A^j J)(1)/J(1),\qquad
 |(\mathcal A^j J)(-1)|/J(1)\le\mathbb E |X|^j . \tag{5}
$$

At either endpoint $e=\pm1$ set $t=e+z/\sqrt n$ and conjugate $\mathcal A$ by $F$. Acting on functions of $z$, with $U=F'/F$, the resulting operator is
$$
 T_e=
 -\frac{\sqrt n(1-t^2)}{n-1}\partial_z^2
 +\left(t-\frac{2(1-t^2)U}{n-1}\right)\partial_z
 +\frac{tU-\tau-(1-t^2)(U'+U^2)/(n-1)}{\sqrt n}.
$$
By (2) all its coefficients and their fixed-order $z$ derivatives are bounded on $|z|\le1$. In particular $tU-\tau=O(\sqrt n)$ and $1-t^2=O(1/\sqrt n)$ there. The second derivative coefficient vanishes at zero. More explicitly
$$
 (\mathcal L f)^{(j)}(e)
 =e\left(1+\frac{2j}{n-1}\right) f^{(j+1)}(e)
 +\left(j+\frac{j(j-1)}{n-1}\right) f^{(j)}(e).
$$
Hence $T_e^j q(0)$, meaning evaluation after applying $T_e^j$, depends only on $q^{(a)}(0)$ for $a\le j$, with coefficient $e^j\prod_{a<j}(1+2a/(n-1))$ on the highest derivative. Indeed conjugating by a nonzero factor preserves the highest derivative term, and the changes of scale cancel. All lower coefficients are bounded by the smoothness just checked.

At $e=1$ let $q(z)=Q(1+z/\sqrt n)/Q(1)$ and $M=\max_{0\le j\le D}|q^{(j)}(0)|\ge1$. Since $q$ is a polynomial of degree at most $D$, (5) and the bounded-coefficient statement give $\mathbb E X^{2j}\ll M$ for every $0\le j\le D$. Cauchy–Schwarz now gives $|\mathbb E X^j|\ll\sqrt M$. Inverting the triangular identities for $j=0,\ldots,D$ gives $M\ll\sqrt M$, hence $M=O(1)$. This proves (4) at $1$. At $-1$ use the same triangular identities with $q(z)=Q(-1+z/\sqrt n)/Q(1)$. Since $F(1)/|F(-1)|=O(1)$, (5) gives bounded outputs there as well. This proves (4).

For part 1 the derivative at $1$ of order $2m$ equals $(2m)!(2d)^{2m}$. Apply (4) and (1) to obtain the stated bounds on $\varepsilon=Q(1)$ and $\mathcal B$. For part 2 put $a=\lfloor D/2\rfloor$. Derivatives through order $a$ at both endpoints determine $Q$ by Hermite interpolation since $2a+2>D$. The matrix for this interpolation is independent of $n$, hence all coefficients are $O(Q(1)n^{a/2})$. Now use (1). When $D=4m$ and $\gamma$ is sufficiently small, the end condition of [the construction](../a06/powers.md) at $d=1$ holds because $16m\sigma^2(1+\sigma^2)^{2m-1}<(1-\sigma^2)^{2m}$ as $\sigma\downarrow0$. This gives the sharpness assertion.

## Sublinear degree

Positive definiteness gives $|J(t)|\le J(1)$ on $[-1,1]$. For $0<b\le b_\gamma$ small enough, factoring $F$ over its zeros gives $F(t)\ge e^{-C_\gamma n b} F(1)$ on $[1-b,1]$. Consequently $\|Q\|_{[1-b,1]}\le Q(1)e^{C_\gamma nb}$. Interpolating on $D+1$ equidistant points in this interval gives
$$
 \|Q\|_{[-1,1]}\le Q(1)e^{C_\gamma n b}(4e/b)^D.
$$
Indeed the $j$th Lagrange basis polynomial has absolute value at most $(2D/b)^D/(j!(D-j)!)$. For $D=0$ use the constant directly. Taking $b=(D+1)/n$ and using $\int |F|\,d\mu\le2\int p^2\,d\mu$ from (3) proves
$$
 \mathcal B\gg_\gamma (K/n)
  \exp\!\big[-O_\gamma((D+1)\log(en/(D+1)))\big],\qquad D=o(n).
$$

## Powers of arbitrary growing degree

Let $Y=(1-t^{2d})^{2m}$ and $Q=Y+\varepsilon$, where $\varepsilon>0$ since $J(1)>0$. By (3) and $0\le Y\le1$,
$$
 \mathcal B\gg_\gamma K\,\varepsilon/(n+\varepsilon).
$$
It suffices to bound $\varepsilon$ from below whenever it is smaller than $c/n$ for a sufficiently small fixed $c>0$.

First, $m\le k$. Otherwise $J^{(2k)}(1)=0$ because $\deg F=2k-1$ and $Y$ has a zero of order $2m$. This contradicts nonnegativity of all Gegenbauer coefficients and positivity of the leading one, since $H_l^{(2k)}(1)>0$ for $l\ge2k$.

For $m\le\sqrt n$, set $t=1-m/n$. Then $F(t)/F(1)\ge e^{-C_\gamma m}$ as before, and $1-t^{2d}\ge m/n$. The inequality $J(t)\le J(1)$ gives $\varepsilon\ge e^{-C_\gamma m}(m/n)^{2m}$. This suffices.

Suppose now $\sqrt n<m\le k$. We first prove
$$
 m s^{2d}\le\log n+O_\gamma(1). \tag{6}
$$
On $[s,1]$, the positive part of $YF$ has integral at most $C n h_k\exp(-2m s^{2d})$ by (3). On $|t|\le c_1/n$ for sufficiently small $c_1=c_1(\gamma)>0$,
$$
 R(t)^2\gg_\gamma n^{-1/2}h_k,\qquad Y(t)\ge\tfrac12.
$$
For the first estimate let $2j$ be the even degree among $k,k-1$. The exact identity
$$
 \frac{H_{2j}(0)^2}{h_{2j}}=
 \frac{\lambda+2j}{\lambda}\,
 \frac{(\lambda)_j}{(\lambda+1/2)_j}
 \frac{\binom{2j}{j}}{4^j}
 \asymp n^{-1/2}
$$
follows by duplication. The middle ratio stays bounded below since $j=O(n)$ and $\lambda\asymp n$. To control nearby values, the Gegenbauer power series gives
$$
 \frac{H_{2j}(t)}{H_{2j}(0)}
 =\sum_{a=0}^j\frac{(-1)^a(\lambda+j)_a j!}{(j-a)!(2a)!}(2t)^{2a}.
$$
The nonconstant part is bounded by $\cosh(Cn|t|)-1$. For the odd term of degree $2b+1$, the series relative to $H_{2b}(0)$ uses $(\lambda+b)_{a+1}$ and $(2t)^{2a+1}/(2a+1)!$ in place of $(\lambda+b)_a$ and $(2t)^{2a}/(2a)!$, along with the bounded factor $(\lambda+2b+1)/(\lambda+2b)$. It is bounded by $C\sinh(Cn|t|)$. Here $b=j$ or $j-1$ and $|H_{2b}(0)|\asymp |H_{2j}(0)|$. The estimate follows by choosing $c_1$ small, since $u$ is fixed. The second estimate follows from $m=O(n)$. This interval has $\mu$-mass $\gg n^{-1/2}$ by the normalized coordinate density, and $F=R^2/(t-s)$ is negative there. The negative part thus costs at least $c_2 h_k/n$. For $\varepsilon<c/n$, choose $c$ small so $\varepsilon[F]_0\le c_2 h_k/(2n)$. Positivity of $[J]_0$ proves (6). In particular $d\gg_\gamma\log n$ since $s\to\sigma>0$.

One further estimate gives $md=O_\gamma(n)$ here. The generating function
$$
 \sum_{l\ge0} C_l^\lambda(\cosh w) z^l=(1-e^wz)^{-\lambda}(1-e^{-w}z)^{-\lambda}
$$
shows that $H_l(\cosh w)$ is a nonnegative linear combination of $e^{j w}$ for integer $j$. Thus
$$
 |J(\cosh(v+i\theta))|\le J(\cosh v)\qquad (v,\theta\in\mathbb R).
$$
Put $a=\cosh(1/(2\sqrt d))$, $z=\cosh((1/2+2i)/\sqrt d)$. Then $a,z=1+O(1/d)$, so $|F(z)|/F(a)\ge e^{-C_\gamma n/d}$ by the root distances. Also
$$
 a^{2d}\to e^{1/4}<2,\qquad
 z^{2d}\to e^{-15/4+2i},\qquad |1-e^{-15/4+2i}|>1
$$
since $\cos 2<0$. Hence $|Y(z)|\ge e^{c_3 m}$ and $Y(a)\le1$ for some absolute $c_3>0$ and large $d$. Comparing $|J(z)|$ with $J(a)$ yields
$$
 (e^{c_3 m}-\varepsilon)e^{-C_\gamma n/d}\le1+\varepsilon.
$$
Since $m>\sqrt n$, this implies $m=O_\gamma(n/d)$.

Finally take $t=1-1/d$. Now $Y(t)\ge(1-e^{-2})^{2m}$ and $F(t)/F(1)\ge e^{-C_\gamma n/d}$. Applying $J(t)\le J(1)$ again gives $\varepsilon\ge\exp(-O_\gamma(n/d))$. Together with $d\gg_\gamma\log n$, this proves part 4.
