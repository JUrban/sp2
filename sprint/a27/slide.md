# Jacobi endpoint comparison from dimension one million

**Theorem.** For every integer $n\ge N$ and integer $k_0$ with $g_0=k_0/n\in[.060,.078]$, let $\tau$ be the largest zero of $H_{k_0}$ and $s_0$ that of $K_{k_0-1}$. Each row gives
$$
 A(n,s_0)\le A(n,\tau)<e^{-cn} K_{k_0-1}(1).
$$
Hence ordinary projection gives $\Delta_n<e^{-cn}K_{k_0-1}(1)((1-s_0)/2)^{n/2}$ when $s_0\le 1/2$. This includes every angle from $K_l$ with $.060\le l/n\le.06125$, since $\tau^2\le S(.06125+1/n)<1/4$ there.

| $N$ | $c$ in natural logs |
|---:|---:|
| $10^6$ | .000054 |
| $2\cdot 10^6$ | .000076 |
| $5\cdot 10^6$ | .000091 |
| $10^7$ | .000098 |

Here the target is specifically the Jacobi endpoint. For fixed angles see [sine.md](sine.md). The present proof uses the same tilted polynomial with a more economical choice of the harmonics in its square. See the [Arb checker](slide.py) and [output](slide.log).

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 9 venv/bin/python -B sprint/a27/slide.py
~~~

## 1. Localization of a Jacobi matrix eigenvector

Write $S(x)=4x(1+x)/(1+2x)^2$, $S_0=S(g_0)$ and $w=1/n$. In the notation of [sine.md §1](sine.md#1-sine-coefficients-in-a-short-degree-interval), use the orthonormal harmonic multiplication matrix, with increasing off-diagonals $b_j$ for edges $(j,j+1)$. The largest eigenvalue of the leading $k_0$ rows and columns equals $\tau$. By the row-sum bound,
$$
 s_0<\tau\le 2 b_{k_0-2}\le\sqrt{S_0}.
$$
Indeed $4b_{k_0-2}^2\le S(g_0-w)/((1-2w)(1-4w))< S_0$ as in [sine.md](sine.md). The first inequality uses interlacing.

Put
$$
 L=\lfloor 4.5 n^{1/3}\rfloor,\quad
 a=\lceil .08 n^{1/3}\rceil,\quad
 \theta=\pi/(L+1),\quad K=k_0-1+a.
$$
Thus $L/n\le.00045$, $a/n\le.000009$. For $j=0,a$ let $\lambda_j$ be the largest eigenvalue on the interval of $L$ consecutive indices ending at $k_0-1+j$. We use
$$
 \lambda_0\ge \tau\cos\theta. \tag{1}
$$
In fact let $f$ be a positive unit top eigenvector on the original $k_0$ indices, and $v$ a unit sine vector of length $L$ as in [sine.md](sine.md). Extend both by zero. Consider all vectors with coordinates $f_i v_{i-h}$ for integer shifts $h$. The sum of their squared norms is one. The sum of their quadratic forms for the original matrix is $\tau\cos\theta$, since $\sum_h v_{i-h}v_{i+1-h}=\cos\theta$. Each quadratic form is bounded by $\lambda_0$ times its squared norm. Indeed moving its nonzero nonnegative coordinates to the rightmost possible consecutive indices can only increase the quadratic form, by monotonicity of the off-diagonals. This proves (1).

Using $v$ as a trial vector on the rightmost $L$ original indices gives
$$
 \tau^2\ge\lambda_0^2\ge S(g_0-L/n)\cos^2\theta>\max(.448^2,S_0-.0014).
$$
Here $4b_{k_0-L-1}^2\ge S(g_0-L/n)$ by [sine.md §1](sine.md#1-sine-coefficients-in-a-short-degree-interval), $S'<3$ throughout the range, and $\cos^2\theta>1-.00006$. For $y=(i+1)/n$ from $g_0-.00045$ through $g_0+.000009$ the checker verifies
$$
 4\sqrt{S_0}\,db_i/dy>2.4 .
$$
Each edge of the interval defining $\lambda_0$ has $b_i\le\sqrt{S_0}/2$. Thus shifting the interval up by $a$ increases every edge by a relative factor of at least $1+2.4a/(2S_0 n)$. Testing with the shifted positive eigenvector gives
$$
 \lambda_a^2\ge\lambda_0^2+2.35a/n
 \ge \tau^2-.124n^{-2/3}+2.35a/n
 >\tau^2+.055 n^{-2/3}.
$$
For the first bound $2.4\lambda_0^2/S_0>2.35$. For the second use (1) and $.253\pi^2/4.5^2<.124$.

Now use a positive unit eigenvector for $\lambda_a$ instead of the sine vector for the construction of $U,V$ in [sine.md §1](sine.md#1-sine-coefficients-in-a-short-degree-interval), on indices $K-L+1,\ldots,K$. Its two parity projections again have equal squared norm $1/2$. Thus
$$
 \int x\,U^2\,d\nu\ge\langle t U,V\rangle^2=\lambda_a^2
 >\tau^2+.055n^{-2/3},\qquad x=t^2 .
$$
The equality holds because both parity blocks of the symmetric matrix contribute the same amount to the eigenvector's quadratic form.

## 2. Low signs and constant term

Use
$$
 \mu_0=(g_0-.00045)^2/9,\quad d=1.14,\quad
 r=\sqrt{20\log n/n},\quad j=S_0/(2-S_0)+.67r,\qquad
 M=8\lfloor \mu_0 n/8\rfloor,\quad J=\lceil jM\rceil.
$$
Take
$$
 E=x^J(x-\tau^2)\big[(2-x)^M+d^M(1+x^{3M})\big]U^2,\qquad P=(t+\tau)E .
$$
Use the low argument in [sine.md §2](sine.md#2-low-signs) with $\tau$ as the sign threshold and $S_0+r$ as the cutoff. Here $r<.017$. With $q=\lceil rn/16\rceil$, the truncated squared norm through $K+2q$ is bounded by $S_0+4a/n+8q/n+8w\le S_0+.51 r$. This follows from $4a/n+16w\le .32 n^{-2/3}+20w<.01r$, verified at $10^6$ and then decreasing relative to $r$. The tail of $U^2\,d\nu$ above $S_0+r$ is bounded by $(1-.49r/.270)^q\le n^{-2}<.01 n^{-2/3}$. The three weights used there increase through this cutoff, since
$$
 2/((2-S_0)(2-S_0-r))<.67.
$$
For even $l\le.055n$, use the same harmonic comparison with $\tau>.448$, the same $.435$ root bound for large $l$, and root bound $.064$ with gap $.13$ at $.2$ for $1\le l<1000$. This gives the low signs and
$$
 [E]_0\ge .04n^{-2/3}(\tau^2)^J(2-\tau^2)^M. \tag{2}
$$

## 3. Other rows

Apply [sine.md §3](sine.md#3-analytic-comparison-with-unequal-input-degrees) with the following changes. For each product $H_iH_j$ in $U^2$, put $g=(i+j)/(2n)$, $v=(i-j)/(2n)$ and $\mu=g^2/9$. Then $g\in[.05955,.07801]$, $\mu\ge\mu_0$, $|v|\le.000225$. Also
$$
 |S(g)-\tau^2|<.0014.
$$
In fact $S(g)\ge S(g_0-.00045)$ and $\tau^2\ge S(g_0-.00045)(1-.00006)$, and both are at most $S(g_0+.000009)$. Use $S'<3$ to obtain the bound. Here $D=(B-\tau^2 I)b$ with $b_l=[H_iH_j]_l$.

In the relative perturbation allowance $e(G)$ of [sine.md §3](sine.md#3-analytic-comparison-with-unequal-input-degrees) use $\omega=10^{-6}$ and $\iota=4(.000225/.04)^2$. Take correction loss $.035$ in place of $.006$. In the upper rows $z\ge2g-3\mu-2\omega$ the left-shift test now requires the lower bound to exceed $S(g)+.0014+W(2g-5\mu)$, accounting for the possible sign of $S(g)-\tau^2$. Both this and (7) of [window.md](window.md) with the updated correction loss are checked by **scalar**.

For the comparison on $.045\le z\le2g-3\mu$, the checker uses radius $\mu/2$ and verifies directly, with the notation of [window.md](window.md),
$$
 e_1=(1+B_{.5})e(2g-z-\mu/2),\quad m=X-e_1-.0014>0,\quad
 e_1+\frac{4w}{\mu}(V_{.5}+e_1)\frac{W+e_1}{m}<.035 .
$$
Indeed $D_l/b_l=W_n(z)-\tau^2\ge m$. The absolute change at a shift $\pm2w$ is bounded by $(4w/\mu)(V_{.5}+e_1)$ by Taylor expansion. Thus the last check proves $(BD)_l/D_l\ge W-.035$, as required.

In the local induction use the updated $e(G)$ and correction loss. In (10) of [window.md](window.md) use $\delta_i=.004+.039i$, requiring initially
$$
 (2w/\mu)(L_{3.21}+e')<.004 (X-V_{3.2}-e-.0014),
$$
which accounts for the changed lower bound for $f_0=W_n-\tau^2$. Here $e=(1+B_{3.6})e(2g-z-3.6\mu)$ and $e'=e/.39$. In the norm alternative test
$$
 X(z+2A\mu)+.0014+e<3(X(z)-e-.0014)
$$
and multiply the right side of the product test (9) by $.975$. Then $3\cdot.975^{M/8}<1$ since $M/8\ge49$. These tests are made by **local** for $z\ge.05$ and $(2g-z)/\mu\ge5$. Its bisection cover also handles the preceding comparison for $z\ge.045$ and $(2g-z)/\mu\ge3$, since $9(2g-.045)/g^2<190$ on the whole degree interval. This proves all required signs before applying $B^J$ above $.05n$. The final shift and §2 give coefficientwise nonnegativity of $E$.

## 4. Quotient

Repeat [sine.md §4](sine.md#4-quotient) using (2) and $h_K/K_{k_0-1}(1)\le20^a$. Now
$$
 \frac{P(1)}{[P]_0 K_{k_0-1}(1)}
 \le3500n^{2/3}20^a
 \exp\left(-M\left[j\log(S_0-.0014)+\log((2-S_0)/d)\right]\right).
$$
For each listed $N$, the checker verifies
$$
 (\mu_0-8/N)\left[(S_0/(2-S_0)+.67\sqrt{20\log N/N})\log(S_0-.0014)
       +\log((2-S_0)/d)\right]
 -(.08N^{-2/3}+1/N)\log20-\frac{\log(3500N^{2/3})}N>c.
$$
All costs decrease for $n\ge N$. This proves the theorem.
