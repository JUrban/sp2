# Sharp asymptotic degree cost of polynomial savings for a fixed base

Fix any sequence $k/n\to\gamma>0$ and use the exact base $F=R^2/(t-s)$, $R=H_k+\sqrt{(1+\gamma)/\gamma}\,H_{k-1}$, from [the fixed powers proof](../a06/powers.md). Set $K=K_{k-1}(1)$, let $s_0$ be the largest zero of $K_{k-1}$, and $\sigma=2\sqrt{\gamma(1+\gamma)}/(1+2\gamma)$.

Let $D_m$ be the least integer $D$ such that, for all sufficiently large $n$, there are real polynomials $Q_n$ of degree at most $D$ for which $J_n=Q_n F$ has nonnegative Gegenbauer coefficients, a positive constant coefficient, $J_n\le0$ on $[-1,s_0]$, and
$$
 J_n(1)/[J_n]_0=O_{\gamma,m}(K n^{-m}).
$$
The degree of the **multiplier** is counted, in addition to the base degree $2k-1$.

**Theorem.** For this base,
$$
 \boxed{\displaystyle \lim_{m\to\infty}\frac{D_m}{m}
   =\frac{4}{\sqrt{1-\sigma^2}}=4(1+2\gamma).} \tag{1}
$$
This takes $n\to\infty$ at each fixed $m$ before taking $m\to\infty$. The lower bound even applies if certificates are required only on an infinite subsequence in $n$. The upper construction uses even multipliers, while the lower bound allows arbitrary real multipliers. This does not bound the degrees needed by Delsarte polynomials that lack the specified factor $F$.

## Limiting functional at low degrees

Let $d\nu=dt/(\pi\sqrt{\sigma^2-t^2})$ on $[-\sigma,\sigma]$. For any polynomial $q$ of fixed degree put
$$
 \Lambda(q)=q(\sigma)+\int\frac{\sigma+t}{\sigma-t}
                   (q(\sigma)-q(t))\,d\nu(t).
$$
If $Q_n$ has bounded degree and converges coefficientwise to $q$, then
$$
 [Q_n F]_0/h_k\ \longrightarrow\ (2/\sigma)\Lambda(q). \tag{2}
$$
Indeed $[F]_0/h_k\to2/\sigma$, and $R^2 d\mu/h_k$ tends in moments to $2(1+t/\sigma)d\nu(t)$. To verify the latter fact use the orthonormal system $\pi_i=H_i/\sqrt{h_i}$. Then $R/\sqrt{h_k}=\pi_k+(1+o(1))\pi_{k-1}$. In evaluating any fixed moment, only finitely many offsets about $k$ occur in the tridiagonal matrix of multiplication by $t$. All connecting edge weights tend to $\sigma/2$. Thus the $j$th moment tends to the constant Laurent coefficient of
$$
 (1+z)(1+z^{-1})\left(\frac{\sigma}{2}(z+z^{-1})\right)^j,
$$
which is the stated moment by integration on the unit circle. Now use the exact divided difference identity (1) of [the multiplier estimates](limits.md). For fixed $l$ we also have $G_l(t)\to t^l$ coefficientwise by the three-term recurrence. Hence
$$
 [Q_n F]_l/h_k=[G_l Q_n F]_0/h_k\longrightarrow (2/\sigma)\Lambda(t^l q).
$$
If $q\ge0$ on $[-\sigma,\sigma]$, then
$$
 \Lambda(t^l q)-\sigma^l\Lambda(q)=
 \int\frac{\sigma+t}{\sigma-t}(\sigma^l-t^l)q(t)\,d\nu(t)\ge0. \tag{3}
$$

## Sufficient multipliers

Suppose $q(t)=(1-t^2)^{2m}U(t^2)^2$ for a fixed real polynomial $U$ with no zeros on $[\sigma^2,\infty)$ and $\Lambda(q)>0$. Then
$$
 Q_n=q+C n^{-m} \tag{4}
$$
works for some fixed $C>0$. Here are the details that extend [the audited argument](README.md).

For fixed $l$ strict positivity of $[qF]_l$ follows from (2)–(3), with $[qF]_0\gg h_k$. For $l\to\infty$, $l=o(n)$, use the reference $B_l$ of (9) in [the fixed powers proof](../a06/powers.md). Then $[F]_l/B_l\to\infty$. Indeed the terms from $H_k$ paired with each fixed $a_jH_{k-j}$ of the correct parity have individual limits $(2j-1)/\beta$, since the binomial ratio tends to one. Any finite initial collection gives a lower bound. On the other hand, writing $q(t)-q(s)=(t^2-s^2)P(t^2)$ gives $[P(t^2)(t+s)R^2]_l=O(B_l)$ by (9) and fixed shifts on the input degrees. Thus $q(s)\to q(\sigma)>0$ enforces positivity here. At $l/n\to2\gamma$ the high-end proof is unchanged, since the leading coefficient of $P$ is positive.

In a compact interior interval use the conjugation by $b_l(i,j)$ from (7) of the fixed powers proof. Let $S$ denote the conjugated multiplication by $t^2$. For $i/n,j/n\to\gamma$ and $l/n\to z$ in that interval the row sum of $S$ tends to
$$
 W(z)=a_z^2/R_z+2a_z(1-a_z)+(1-a_z)^2 R_z
     =\sigma^2(1+x)^2/(4x)\ \ge\ \sigma^2 ,
$$
where
$$
 a_z=z/(1+2z),\qquad R_z=
 \frac{(1+\gamma+z/2)(\gamma-z/2)}
      {(1/2+\gamma+z/2)(1/2+\gamma-z/2)},\qquad x=\eta(z)/r^2>0.
$$
This follows by cancelling in (4) of that proof for the ratio $b_{l+2}/b_l\to R_z$, as also used in [the explicit exponential argument](../a06/explicit.md). The last equality is algebraic. Since only fixed shifts occur, $f=U(S)^2 1$ converges locally to $U(W(z))^2$ along these sequences. It is uniformly smooth and bounded below by a positive constant for input degrees sufficiently close to $\gamma n$, by compactness.

Now apply the induction in (7) to $(1-S)^{2m} f$ starting from $f$ instead of $1$. Its leading term is $v^{2m} f$ and the same error estimate holds, because $f$ is uniformly smooth. Thus (6) holds with $q$ in place of $y(t^2)$. The logarithmic truncation and its residual estimate (8) use only fixed shifts and bounded coefficients of $P$. They apply verbatim, giving $[qF]_l\ge-O(n^{-m})[F]_l$. The sign and quotient for (4) follow as before.

A simple choice is $U(x)=x^j$ with $j=\lceil m\sigma^2/(1-\sigma^2)\rceil$. Then $(1-x)^m x^j$ is nondecreasing through $x=\sigma^2$, so $\Lambda(q)\ge q(\sigma)>0$. This already gives $D_m\le4m+4j$. The next construction improves the coefficient of $m$.

## Upper bound via real roots below the endpoint

Put $a=\sigma^2$ and fix $\delta>1/\sqrt{1-a}-1$. Choose $0<b<a$ sufficiently close to $a$ that
$$
 w(x)=1+\delta-\frac{\sqrt{1-b}}{1-x}>0\qquad(0\le x\le a).
$$
On $[0,b]$ take the positive measure
$$
 d\omega(y)=w(y)\frac{dy}{\pi\sqrt{y(b-y)}}.
$$
Its mass is $\delta$. The logarithmic potential
$$
 f(x)=\log(1-x)+\int\log|x-y|\,d\omega(y)
$$
is continuous on $[0,a]$, constant on $[0,b]$, and strictly increasing on $[b,a]$.

To check these assertions, the arcsine probability measure $d\omega_0=dy/(\pi\sqrt{y(b-y)})$ has Cauchy transform
$$
 I(z)=\int\frac{d\omega_0(y)}{z-y}=\frac1{\sqrt{z(z-b)}}
$$
with branch asymptotic to $1/z$ at infinity. This follows for $z>b$ by $y=b(1+\cos\theta)/2$ and a tangent half-angle substitution, then by analytic continuation. The value at $1$ gives the mass assertion. Partial fractions give
$$
 -\frac1{1-z}+\int\frac{d\omega(y)}{z-y}=w(z)I(z).
$$
For $b<x\le a$ this is the positive derivative of $f$. On compact subintervals of $(0,b)$ the real part from the upper half plane tends uniformly to zero. Integrate along a horizontal segment and let its height decrease to zero to conclude constancy. The logarithmic integrals extend continuously to the real segment, including the endpoints, since any interval of length $u$ has $\omega$-mass $O(\sqrt u)$, and the local absolute log integral on $|x-y|<u$ is $O(\sqrt u(1+|\log u|))$ by dyadic subdivision. This also justifies the horizontal limit.

Choose $j_m=\lceil\delta m\rceil$ points $y_i$ in $[0,b]$ with $m^{-1}\sum_{i=1}^{j_m}\delta_{y_i}\to\omega$ weakly, for example equal quantiles. Let
$$
 U_m(x)=\prod_i(x-y_i),\qquad p_m(x)=(1-x)^m U_m(x).
$$
For all large $m$, $|p_m|$ on $[0,a]$ has its maximum at $a$. Indeed $m^{-1}\log|p_m|$ and its first derivative converge uniformly on $[b',a]$ to $f$ and $f'$ for any fixed $b<b'<a$, so it is increasing there. On $[0,b']$ the upper limit of its maximum is at most $f(b')<f(a)$. To see this take a converging subsequence of maximizing points and replace $\log|x-y|$ by the continuous upper bound $\max(-T,\log|x-y|)$ before applying weak convergence. Then let $T\to\infty$.

Consequently $q_m(t)=p_m(t^2)^2$ has $\Lambda(q_m)\ge q_m(\sigma)>0$, and $U_m$ meets the zero restriction. Apply (4) separately for each such $m$. This yields $\limsup D_m/m\le4(1+\delta)$. Let $\delta$ decrease to $1/\sqrt{1-a}-1$.

## Lower bound via the unit disk

Fix $m$ and any qualifying degree $D$. Normalize the maximum absolute monomial coefficient of $Q_n$ to one by positive rescaling and pass to a coefficientwise limit $q\ne0$. Formula (2) gives $[J_n]_0=O(h_k)$. Since $F(1)\asymp h_k^2$ and $K\asymp h_k$, the quotient assumption implies $Q_n(1)=O(n^{-m})$. The two endpoint derivative estimates (4) of [the multiplier estimates](limits.md) show that
$$
 (1-t^2)^{2m}\mid q(t).
$$
Here $m,D$ are fixed when taking the limit in $n$. Also $\Lambda(q)\ge0$ by (2), and $q\ge0$ on $[-\sigma,\sigma]$ because $s_0\to\sigma$, $F\le0$ below $s_0$, and the isolated zeros of $F$ do not affect nonnegativity by continuity.

Suppose $D\le c m$ for a fixed $c<4/\sqrt{1-\sigma^2}$. Choose $0<r<r'<\sigma$ such that $c<4/\sqrt{1-r^2}$. Scale $q$ so that $\max_{[-r,r]} q=1$. The polynomial
$$
 g(z)=z^D q\big(r(z+z^{-1})/2\big)
$$
has modulus at most one on the unit circle and zeros of multiplicity at least $2m$ at $\pm u$, where $u=e^{-\alpha}$, $\alpha=\operatorname{arcosh}(1/r)$. Divide by $((z^2-u^2)/(1-u^2 z^2))^{2m}$ and apply the maximum modulus principle. For $r'\le t=r\cosh y\le\sigma$ this gives
$$
 |q(t)|\le e^{D y}\left(\frac{\sinh(\alpha-y)}{\sinh(\alpha+y)}\right)^{2m}.
$$
The logarithmic derivative in $y$ of the ratio in parentheses equals
$-\coth(\alpha-y)-\coth(\alpha+y)\le-2\coth\alpha=-2/\sqrt{1-r^2}$ by convexity. Since $y\ge\operatorname{arcosh}(r'/r)>0$, we obtain $|q(t)|\le e^{-c_1m}$ on $[r',\sigma]$ for some $c_1>0$ independent of $m$.

Markov's polynomial inequality on $[r',\sigma]$ now bounds $|q'|$ there by $O(m^2 e^{-c_1m})$. In $\Lambda(q)$ the contribution of this segment, including its endpoint difference quotient, is thus $O(m^2e^{-c_1m})$. On $[-\sigma,r']$ the term with $q(\sigma)$ costs $O(e^{-c_1m})$. The remaining term is nonpositive and contributes at most $-c_2/m^2$ for some $c_2>0$. Indeed on $[-r,r]$ the density times $(\sigma+t)/(\sigma-t)$ is bounded below by a positive constant, and Markov's inequality there gives a subinterval of length $\gg m^{-2}$ on which $q\ge1/2$. Therefore $\Lambda(q)<0$ for all sufficiently large $m$, a contradiction. This proves the matching lower bound and (1).

## Size of the degree error

The arguments give the more quantitative statement
$$
 D_m=4(1+2\gamma)m+O_\gamma\big(m^{1/3}(\log m)^{2/3}\big).
$$
Here are the uniformity details. Set $\eta=B(\log m/m)^{2/3}$ for large $B$ depending only on $\gamma$.

For the upper bound take $j_m=\lceil(2\gamma+\eta)m\rceil$, $\delta=j_m/m$ and $b=a-c\eta$ with $c>0$ sufficiently small depending on $a=\sigma^2$. Then $w(a)\ge\eta/2$ by the mean value theorem and $1+2\gamma=1/\sqrt{1-a}$. Taking $b'=(b+a)/2$ gives $f'(x)\gg_\gamma\sqrt\eta$ for $b'\le x\le a$ and $f(a)-f(b')\gg_\gamma\eta^{3/2}$. Choose one point per consecutive interval of $\omega$-mass $1/m$. The quadrature error on a function of bounded variation is at most its total variation divided by $m$, by summing the oscillations. For $g_x(y)=\max(-4\log m,\log|x-y|)$ the variation is $O(\log m)$ uniformly in $x\in[0,a]$. The integral error from clipping is at most
$$
 \int_{4\log m}^\infty \omega\{y:|x-y|<e^{-u}\}\,du=O_\gamma(m^{-2})
$$
since the interval mass bound above is uniform for $b\to a>0$ and bounded $\delta$. At $x=a$ no clipping occurs. Thus $m^{-1}\log|p_m(x)|\le f(x)+O_\gamma((\log m)/m)$ throughout, with a matching lower bound at $a$. On $[b',a]$ the derivative error is $O_\gamma(1/(m\eta))$ by the variation of $1/(x-y)$. For large $B$, the potential gap exceeds the errors in values and the derivative remains positive. This proves the claimed upper error.

For the lower bound suppose $D/m\le4/\sqrt{1-\sigma^2}-\eta$. Take $r=\sigma-c\eta$, $r'=(r+\sigma)/2$ with $c>0$ small enough that $4/\sqrt{1-r^2}-D/m\ge\eta/2$. Then $\operatorname{arcosh}(r'/r)\gg_\gamma\sqrt\eta$, so the disk bound on $[r',\sigma]$ is $\exp(-c_3 m\eta^{3/2})$ for some $c_3>0$ depending only on $\gamma$. The upper error terms in $\Lambda$ are now $O_\gamma((m^2/\eta)\exp(-c_3 m\eta^{3/2}))$, using the length of $[r',\sigma]$ in Markov's inequality. For the mass lower bound use $(\sigma+t)/(\sigma-t)\gg_\gamma\eta$ throughout $[-r,r]$ and $d\nu/dt\gg_\gamma1$. The negative contribution is at least of order $\eta/m^2$ in absolute value. Choosing $B$ large forces the contradiction as before.

## Exact test for the original fixed powers

For $q(t)=(1-t^{2d})^{2m}$ the condition $\Lambda(q)>0$ in (4) is necessary as well as sufficient for a quotient $O(n^{-m} K)$ using this power plus a positive constant. Necessity follows from (2) and the lower bound on that constant in [part 1](limits.md). If $\Lambda(q)\le0$, the constant must tend to zero to achieve the proposed quotient by (1) of that file, and then $[J_n]_0/h_k$ cannot be bounded below by a positive constant. For sufficiency use $U(x)=(1+\cdots+x^{d-1})^m$ in (4).

The test is elementary. Expanding the divided difference gives $\Lambda(t^{2j})=(4j+1)\binom{2j}{j}(\sigma^2/4)^j$ by the arcsine moments. Thus the exact criterion is
$$
 \sum_{j=0}^{2m}(-1)^j\binom{2m}{j}(4jd+1)
             \binom{2jd}{jd}(\sigma^2/4)^{jd}>0.
$$
For example $m=d=1$ gives $1-5\sigma^2+(27/8)\sigma^4>0$, sufficient at the classical packing angle. For each fixed pair $m,d$, the left side has just one zero for $0<\sigma<1$. After division by $q(\sigma)$ it equals
$$
 1-\int_{-1}^1\frac{1+x}{1-x}
 \left[\left(1+\frac{\sigma^{2d}}{1-\sigma^{2d}}(1-x^{2d})\right)^{2m}-1\right]
 \frac{dx}{\pi\sqrt{1-x^2}},
$$
strictly decreasing from one to minus infinity.

For comparison, let $d_{\min}(m)$ be the least positive integer $d$ passing this test at fixed $\sigma$. Its growth is
$$
 d_{\min}(m)=
 \frac{\log m+\tfrac12\log\log m}{\log(1/\sigma^2)}+O_\sigma(1).
$$
Indeed put $\lambda_d=\sigma^{2d}/(1-\sigma^{2d})$ and $c_d=\binom{2d}{d}/4^d$. Bounding $(1+u)^{2m}-1$ between $2mu$ and $2mu\, e^{2mu}$ for $u\ge0$ shows that the integral in the last display for the test lies between
$$
 2m\lambda_d((4d+1)c_d-1)
 \quad\text{and}\quad
 2m\lambda_d((4d+1)c_d-1)e^{2m\lambda_d}.
$$
By Stirling the first expression is comparable to $m\sigma^{2d}\sqrt d$, decreasing up to constant factors for large $d$. For $d$ a sufficiently large fixed amount below the displayed threshold the lower estimate exceeds one, also for every smaller $d$ by eventual monotonicity of $\sigma^{2d}\sqrt d$ and direct divergence at bounded $d$. A sufficiently large fixed amount above it makes the upper estimate less than one. Thus the original powers need multiplier degree of order $m\log m$, whereas the optimized multipliers above need only linear degree in $m$.
