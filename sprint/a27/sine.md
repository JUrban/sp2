# Fixed-angle and Jacobi inequalities from dimension ten million

**Theorem.** For every real $g_0\in[.060,.078]$ let
$$
 S(x)=4x(1+x)/(1+2x)^2,\quad S_0=S(g_0),\quad s=\sqrt{S_0},
 \quad k_0=\lfloor g_0 n\rfloor.
$$
Each row of the table gives the following bound in every integer dimension $n\ge N$,
$$
 A(n,s)< e^{-cn} K_{k_0-1}(1).
$$
This includes the kissing angle exactly. It holds also at the largest zero $s_0$ of $K_{k_0-1}$ by monotonicity. Indeed $s_0$ lies below the largest zero of $H_{k_0-1}$ by interlacing and positivity of $K_{k_0-1}$ above that zero. The squared zero is at most $S(g_0-1/n)/((1-2/n)(1-4/n))<S_0$ by [the recurrence bound](finite.md#1-parameters), since $S'(x)=4/(1+2x)^3>6S_0$ for $0\le x\le g_0$. Ordinary projection gives $\Delta_n<e^{-cn}K_{k_0-1}(1)((1-s)/2)^{n/2}$ when $s\le1/2$.

| $N$ | $c$ in natural logs |
|---:|---:|
| $10^7$ | .000034 |
| $2\cdot 10^7$ | .000068 |
| $5\cdot 10^7$ | .000093 |
| $10^8$ | .000104 |
| $10^9$ | .000120 |
| $10^{10}$ | .000123 |

The limiting saving over the classical Jacobi asymptotics is at least
$$
 c(g_0)=\frac{g_0^2}9\log\frac{S_0^{S_0/(2-S_0)}(2-S_0)}{1.10} .
$$
With the same angles as in [window.md](window.md), this gives
$$
 \limsup_n n^{-1}\log_2 A(n,1/2)<.401158178,\qquad
 \limsup_n n^{-1}\log_2\Delta_n<-.599242428 .
$$
No comparison with the strongest available bounds is intended. Reproduce the [interval checks](sine.py) and [output](sine.log) using the command

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 9 venv/bin/python -B sprint/a27/sine.py
~~~

## 1. Sine coefficients in a short degree interval

The [earlier effective proof](finite.md) used a weighted bridge for the low indices. Here a combination of harmonics gives a direct quantitative first moment. Write $w=1/n$, $x=t^2$, $p=k_0+1$, $L=\lceil 1.30 n^{1/3}\rceil$, $K=p+L-1$ and
$$
 \theta=\pi/(L+1),\qquad v_i=\sqrt{2/(L+1)}\,\sin((i+1)\theta),\qquad
 U=\sqrt2\sum_{0\le i<L,\ i\text{ even}} v_i H_{p+i}/\sqrt{h_{p+i}} .
$$
Use $V$ for the odd counterpart. Both have norm one in $L^2(\nu)$. Indeed $v$ is a unit eigenvector with eigenvalue $2\cos\theta$ of the path adjacency matrix and its projections onto the two parities have equal norm by symmetry of that matrix and its action interchanging the parities. The squared polynomial $U^2$ is even.

Using the increasing off-diagonals $b_j$ from [finite.md §1](finite.md#1-parameters), we have
$$
 \langle t U,V\rangle=2\sum_{i=0}^{L-2} b_{p+i} v_i v_{i+1},
 \qquad\sum_{i=0}^{L-2} v_i v_{i+1}=\cos\theta .
$$
Put $\alpha=.000029$, so $L/n<\alpha$. For $y=(j+1)/n$, $Q=y(1+y-3w)$ and $T=(1-2w)(1-4w)$, the off-diagonal equals $\sqrt{Q/(4Q+T)}$. At $j=p-1$, $4b_{p-1}^2\ge S(p/n)\ge S_0$. Indeed the relative factor in its denominator compared to the $w=0$ formula is
$$
 (1-4w/(1+2y))(1-2w/(1+2y))\le 1-3w/(1+y)
$$
in this range. The checker verifies for $g_0\le y\le g_0+\alpha$ that
$$
 \frac{db_j}{dy}=\frac{(1+2y-3w)T}{2\sqrt Q(4Q+T)^{3/2}}\ge h,\qquad h=1.26/(2s).
$$
Thus $b_{p+i}\ge (s/2)+h(i+1)/n$. The products $v_i v_{i+1}$ are symmetric in $i\leftrightarrow L-2-i$. With $d\pi=U^2d\nu$ we get
$$
 \int x\,d\pi\ge \langle t U,V\rangle^2
 \ge (s+hL/n)^2\cos^2\theta
 \ge S_0+1.26L/n-.254\pi^2/(L+1)^2
 \ge S_0+.14 n^{-2/3}. \tag{1}
$$

## 2. Low signs

Take the construction
$$
 \mu_0=g_0^2/9,\quad a=\sqrt{20\log n/n},\quad
 j=S_0/(2-S_0)+.67a,\quad
 M=8\lfloor \mu_0 n/8\rfloor,\quad J=\lceil jM\rceil,\quad d=1.10,
$$
$$
 E=x^J(x-S_0)\big[(2-x)^M+d^M(1+x^{3M})\big]U^2,\qquad P=(t+s)E.
$$
Here $a<.006$. Truncate the multiplication matrix at index $K+2q$ to compute the $q$th moment of $x$ for $q=\lceil an/16\rceil$. Its squared operator norm is at most
$$
 S(g_0+(L+2q)/n)/T
 \le S_0+4L/n+8q/n+8w
 \le S_0+.53a.
$$
For the last inequality, $4L/n+16w\le 4(1.30)n^{-2/3}+20w<.03a$, verified at $10^7$ and then decreasing relative to $a$. Therefore
$$
 \int_{x>S_0+a}d\pi\le (1-.47a/.264)^q \le n^{-2}
 <.01 n^{-2/3}.
$$

For even $l\le.055n$, use the low-index comparison of [finite.md §3](finite.md#3-low-indices). For $1\le l<1000$ use root bound $.021$ and gap $.17$ in place of $.01$ and $.19$. Thus $|H_l(t)|\le H_l(s)$ for $|t|\le s$ and $H_l(t)\ge H_l(s)>0$ for $|t|\ge s$. Each weight $f$ among $x^J(2-x)^M,x^J,x^{J+3M}$ is increasing through $S_0+a$ because
$$
 (S_0+a)/(2-S_0-a)-S_0/(2-S_0)\le .67a .
$$
Hence up to that cutoff $(x-S_0)f(x)H_l(t)$ is at least $(x-S_0)f(S_0)H_l(s)$, and above the cutoff the former expression is nonnegative. Integration against $\pi$ and (1) prove all these signs, including
$$
 [E]_0\ge .1 n^{-2/3} S_0^J (2-S_0)^M . \tag{2}
$$

## 3. Analytic comparison with unequal input degrees

For $l/n\ge.05$ prove (3) of [window.md](window.md#row-weights-and-the-correction) separately for each $b_l=[H_i H_j]_l$ occurring in $U^2$, now using letters $i,j$ for the two input degrees. They have the same parity. Their scalar multipliers in the expansion are positive. Take
$$
 g=(i+j)/(2n),\quad v=(i-j)/(2n),\quad
 S=S(g),\qquad \mu=g^2/9 .
$$
Then $g_0\le g\le .07803$, $|v|\le.000015$, $0\le S-S_0<.00012$, $M/n\le\mu$.
Use $D=(B-S_0 I)b$. In the required range $z=l/n\ge.045$ the lower support restriction $l\ge|i-j|$ is automatic, and the upper endpoint is $2gn$. By [(21)](../a06/explicit.md), in the notation of [finite.md §4](finite.md#4-finite-comparison-of-the-correction-rows) the only change to the ratio $R_n(z)$ is multiplication by
$$
 \frac{1-4v^2/(1+z-2w)^2}{1-4v^2/(z+2w)^2}.
$$

We give details of the sharpened perturbation allowance used for the larger $w$. Take disks centered at $z$ with radius $r\le3.6\mu$ and gap $G=2g-z-r>0$. Define $\omega=10^{-7}$, $\iota=4(.000015/.04)^2$ and
$$
 e(G)=\frac1{(1-2\omega/G)(1-2\omega/.04)^4(1-6\omega/.95)^7(1-\iota)^2}-1 .
$$
On the disks used below this bounds the Taylor norm of the relative perturbation of each of the four products of §4 from its $w=v=0$ counterpart. Indeed the exceptional factor involving $2g-z$ uses a shift at most $2w$. Among the other eleven affine factors at most four have unperturbed argument $z$, with shifts at most $2w$. All other factors have margin at least $.95$ and shifts at most $6w$. Each of the two additional imbalance factors has perturbing term of norm at most $\iota$ before possible inversion, since even allowing the finite shifts their denominators before squaring have margin above $.04$. The product bound follows by the same geometric expansion as before.

For $.045\le z\le 2g-3\mu$ use radius $\mu/2$. Then $e(G)<.00024$. The estimates in §4 still give $X>.003$, $W<7$, $\lambda_\pm<.38$ and $V_{.5}<.25X$. Thus
$$
 |W_n-W|_{\mu/2}\le E_1=.00024(1+W/.81)<\min(.11X,.0024).
$$
In particular $D_l/b_l\ge X-E_1>0$. At either shift $\pm 2w$ the change of $W_n$ costs at most $(4w/\mu)(.25X+E_1)<.00041(X-E_1)$. Consequently $(BD)_l/D_l\ge W-.006$. For $z\ge2g-3\mu-2\omega$ the same left-shift argument of §4 applies with $\omega$ in place of $10^{-8}$ and an extra factor $1-\iota$ in the lower bound. The checker verifies it still exceeds $S+W(2g-5\mu)$. These prove the comparison (5) of [window.md](window.md) up to $\zeta=2g-5\mu$ with loss $.006$. The high-end (7) with all $w_i$ reduced by $.006$ is checked in **scalar** as well.

For the local induction follow [finite.md §5](finite.md#5-effective-local-induction) with
$$
 e=(1+B_{3.6})e(2g-z-3.6\mu),\quad e'=e/.39,\quad
 \delta_i=.0005+.039i
$$
and correction loss $.006$. The first factor in $e$ converts the relative estimate to the sum of absolute error norms. The checker verifies the sign alternative with initial allowance $.0005$ or the small norm alternative with factor $.997$. For the latter the additional test is
$$
 X(z+2A\mu)+.00012+e<3(X(z)-e).
$$
This ensures that the norm of $f_0=W_n-S_0$ divided by $D_l/b_l$ is at most three. Now $M/8\ge499$ and $3\cdot.997^{499}<1$, so the correction still absorbs the norm. This completes the proof at $z\ge.05$ for each pair before applying $B^J$. Finally $2J/n<.005$, so these signs and §2 give coefficientwise nonnegativity of $E$.

## 4. Quotient

Cauchy–Schwarz gives $U(1)^2\le K_K(1)\le 2h_K$. The latter uses $h_i/h_{i-1}\ge (n+i-3)/i>2$ for $1\le i\le K$. Also $h_K/K_{k_0-1}(1)\le20^{L+1}$, using $k_0/n\ge .060-w$ and $(1+3w)(1+.07803)/(.060-w)<20$. By (2), $P(1)\le6d^M U(1)^2$, $[P]_0=s[E]_0$ and $S_0>.2$, hence
$$
 \frac{P(1)}{[P]_0 K_{k_0-1}(1)}
 \le 1500n^{2/3}20^{L+1}
 \exp\left(-M\left[j\log S_0+\log((2-S_0)/d)\right]\right).
$$
Since $P\le0$ on $[-1,s]$, this proves the limiting rate. For the finite table the checker verifies uniformly at each listed $N$
$$
 (\mu_0-8/N)\left[(S_0/(2-S_0)+.67\sqrt{20\log N/N})\log S_0+\log((2-S_0)/d)\right]
 -(1.30 N^{-2/3}+2/N)\log20-\frac{\log(1500N^{2/3})}N>c.
$$
All costs decrease for $n\ge N$. This proves the theorem.
