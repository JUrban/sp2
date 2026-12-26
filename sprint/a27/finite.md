# Effective exponential endpoint improvements

**Theorem.** For every integer $n\ge N$ and every integer $.060n\le k_0\le.078n$, take $s_0$ to be the largest zero of $K_{k_0-1}$. Each row of the table gives
$$
 A(n,s_0)<e^{-cn}K_{k_0-1}(1).
$$
Hence if $.060n\le l\le.06125n$ and $s_0$ is the largest zero of $K_l$, then
$$
 \Delta_n<e^{-cn}K_l(1)\big((1-s_0)/2\big)^{n/2}.
$$
The second assertion uses $k_0=l+1$ and ordinary projection, since the root bound below gives $s_0<1/2$ in that range.

| $N$ | $c$ in natural logs | $\beta$ | $\rho$ | $\alpha$ |
|---:|---:|---:|---:|---:|
| $10^8$ | .000020 | .079 | .0000304 | .0000172 |
| $2\cdot10^8$ | .000050 | .0563 | .0000214 | .0000125 |
| $5\cdot10^8$ | .000075 | .0353 | .0000130 | .0000086 |
| $10^9$ | .000088 | .0258 | .0000092 | .0000064 |
| $2\cdot10^9$ | .000097 | .0188 | .0000064 | .0000049 |
| $10^{10}$ | .000109 | .0096 | .0000027 | .0000029 |

These are comparisons with a specified Jacobi formula. The proof makes [the tilted square construction](window.md) effective. It uses a finite moment ratio estimate from weighted random walk bridges in place of its low-index asymptotic. The [checker](finite.py) uses python-flint and the functions **constants** and **excess** of [window.py](window.py). See [output](finite.log).

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 9 venv/bin/python -B sprint/a27/finite.py
~~~

## 1. Parameters

Fix a row and put
$$
 S(x)=4x(1+x)/(1+2x)^2,\quad g_0=k_0/n,\quad
 w=1/n,\quad k=k_0+\lceil\alpha n\rceil,\quad g=k/n,\quad
 S=S(g),\qquad s^2=(1+10^{-7})S(g_0),\quad s>0.
$$
Here $S(x)$ denotes the function, and $S$ without an argument denotes its value at $g$. Take the polynomial $P=(t+s)E$ in [window.md](window.md) with
$$
 \mu=g^2/9,\quad d=1.10,\quad j=S/(2-S)+\beta,\quad
 M=8\lfloor \mu n/8\rfloor,\quad J=\lceil jM\rceil,\quad r=\lceil\rho n\rceil .
$$
Thus the squared harmonic has degree index $k$, slightly above the comparison degree. Throughout,
$$
 .060\le g\le.07802,\quad
 .0004\le\mu<.00068,\quad j<.225,\quad r/n<.000031,\quad
 .45<s,\quad .2<s^2<S<.253 .
$$
Since $S'(x)=4/(1+2x)^3$,
$$
 \frac{4\alpha}{(1+2\cdot.07802)^3}-.253\cdot10^{-7}
 \le S-s^2 \le 4(\alpha+1/N). \tag{1}
$$

The orthonormal harmonic recurrence has positive off-diagonals
$$
 b_i^2=\frac{(i+1)(n+i-2)}{(n+2i-2)(n+2i)}
   =\frac{Q_i}{4Q_i+(n-2)(n-4)},\qquad Q_i=(i+1)(n+i-2).
$$
They increase with $i$. The largest zero of $H_p$ is at most twice the largest off-diagonal in the leading $p$ rows, hence its square for $p\ge1$ is at most
$$
 S(p/n)/((1-2w)(1-4w)).
$$
For $p=1$ the root is zero. Otherwise $Q_i\le p(n+p)$ for the relevant edges. Therefore the top zero of $H_{k_0}$ lies below $s$, and $s_0<s$ by interlacing and positivity of $K_{k_0-1}$ above the highest zero of $H_{k_0-1}$. For the packing application $g_0\le.06125+w$, giving $s<1/2$.

## 2. A finite moment ratio from bridges

Let $x=t^2$ and let $\pi$ denote the probability measure $H_k(t)^2\,d\nu(t)/h_k$, where $\nu$ is spherical coordinate measure. Put $m_a=\int x^a d\pi$. For $0\le a\le r$,
$$
 \boxed{\displaystyle \frac{m_{a+1}}{m_a}
 \ge S(1-3w)\left(1-\frac1{2a+2}\right)e^{-400a/n^2}.} \tag{2}
$$

To prove this, $m_a$ is the sum of weights of all $2a$-step bridges from $k$ back to $k$, with steps $\pm1$ and edge weight $b_i$ between levels $i$ and $i+1$. The walk stays far above zero. Given a bridge, choose two of the $2a+2$ positions for inserted steps, and put $+1,-1$ or $-1,+1$ in them. Every longer bridge results exactly $(a+1)^2$ times by marking one up step and one down step. Thus the desired ratio is
$$
 \frac{2\binom{2a+2}{2}}{(a+1)^2}=4-\frac2{a+1}
$$
times the mean relative weight, with the original bridges sampled proportionally to their weights, and the insertion positions and orientation sampled uniformly.

For fixed positions let $h_1,h_2$ be the heights relative to $k$ at the two original vertices of insertion, allowing coincident vertices. The geometric mean of the inserted edge weights over orientations is at least $b_{k+h_1-1} b_{k+h_2-1}$ by monotonicity. The intervening edges move up one level or down one level. Treat the displayed formula for $b_i$ as a smooth function. Throughout the needed range, $i\ge.059 n$, we have
$$
 (\log b_i)''\ge-\tfrac12\big((i+1)^{-2}+(n+i-2)^{-2}\big)
 > -200/n^2.
$$
Thus each intervening edge contributes at least $e^{-100/n^2}$ in geometric mean relative to its original weight. The arithmetic mean of the two relative weights is at least
$$
 e^{-200a/n^2} b_{k+h_1-1} b_{k+h_2-1}. \tag{3}
$$

The weighted expectation of the product on the right is at least its expectation under the uniform bridge law. Here are details of the positive correlation used in this step. Generate a uniform bridge from independent uniform variables on $[0,1]$. At height $h$ with $L$ steps left, move up with probability $(L-h)/(2L)$, using the upper part of the next uniform variable's range. The heights are increasing functions of the variables. Indeed at equal current height this is immediate, and two different admissible heights at the same time differ by at least two, so their order cannot be reversed in one step. The total path weight is increasing in the heights because $b_i$ is increasing and each edge index is the smaller adjacent height plus $k$. The product on the right of (3) is also increasing. Two increasing functions of independent variables have nonnegative covariance by induction, conditioning on the last variable and applying the one-variable assertion to the conditional expectations. That assertion follows by taking the mean product of differences on two independent copies. Dividing by the mean path weight gives the expectation comparison.

Under the uniform law each height has mean zero and variance at most $a$. Indeed at step $j$ its variance is $j(2a-j)/(2a-1)$ by sampling without replacement for $a>0$. Taylor's inequality for $\log b_i$ about $k-1$ now gives
$$
 \mathbb E\log b_{k+h_i-1}\ge\log b_{k-1}-100a/n^2 .
$$
Jensen's inequality and (3) bound the mean relative weight below by $b_{k-1}^2 e^{-400a/n^2}$. Since $4 b_{k-1}^2\ge S(1-3w)$ this proves (2), also when $a=0$.

Multiplying (2) gives
$$
 m_r\ge S^r/(4\sqrt r),\qquad m_{r+1}/m_r>s^2+.000002 . \tag{4}
$$
For the first bound use $\prod_{i=1}^r(1-1/(2i))\ge1/(2\sqrt r)$ by induction, and $(1-3w)^r e^{-200r^2/n^2}>1/2$. For the second use (1) and subtract from $S$ at most
$$
 .253\left(3/N+1/(2\rho N)+400(\rho+1/N)/N\right)
$$
by (2). The checker verifies the margin for each row.

## 3. Low indices

Put $x_*=S+.004$. There is a uniform tail estimate
$$
 \int_{x>x_*} x^r d\pi < .000001\,m_r . \tag{5}
$$
Indeed the integral is at most $m_{2r}/x_*^r$. Truncate the multiplication matrix at index $k+4r$ when computing $m_{2r}$. Its squared operator norm is at most $S(g+4r/n)/((1-2w)(1-4w))$ by the row-sum argument, hence at most $S+\ell$ with $\ell=16(\rho+1/N)+8/N$. By (4) the tail divided by $m_r$ is at most
$$
 4\sqrt r\left(\frac{(1+\ell/.2)^2}{1+.004/.253}\right)^r
 \le 4\sqrt{(\rho+1/N)n}\ e^{-\tau\rho n},
 \qquad \tau=1-\frac{(1+\ell/.2)^2}{1+.004/.253}.
$$
The checker verifies $\tau\rho N>1$ and the desired bound at $N$, so the bound holds thereafter.

For even $l\le.055n$,
$$
 |H_l(t)|\le H_l(s)\quad(|t|\le s),\qquad
 H_l(t)\ge H_l(s)>0\quad(s\le |t|\le1).
$$
The top zeros for $1\le l\le.055n$ lie below $.435$ by §1. The energy comparison from [window.md](window.md#low-indices-by-a-one-sided-integral) at $.44$ bounds the squared maximum on $[-.44,.44]$ by $(1+.055/.005^2)H_l(.44)^2$ for $l\ge1000$. Also $H_l(.44)/H_l(s)\le(1.44/1.45)^l$ by factoring over the roots. These suffice. For $1\le l<1000$ the roots are below $.01$. Use $.2$ in place of $.44$, with squared factor $1+1000w/.19^2$ and ratio at most $1.2/1.45$. Above the respective comparison point up to 1 use monotonicity. The constant case is immediate.

Consider each weight $f(x)$ separately among $x^J(2-x)^M,x^J,x^{J+3M}$. All satisfy that $f(x)/x^r$ is increasing through $x_*$. Indeed the first has logarithmic derivative with respect to $\log x$ at least
$$
 J-M x_* /(2-x_*)\ge
 M\left(\beta-\frac{.008}{(2-.253)(2-.253-.004)}\right)>r
$$
for $f$ itself. This is the most restrictive case. Consequently for $x\le x_*$,
$$
 (x-s^2) f(x)H_l(t)\ \ge\
 (x-s^2)x^r\,\frac{f(s^2)}{(s^2)^r}H_l(s).
$$
For $x>x_*$ the left side is nonnegative. Integration against $\pi$ and (4)–(5) give a positive lower bound of
$$
 .000001\,m_r\,\frac{f(s^2)}{(s^2)^r}H_l(s)
 \ \ge\ \frac{.000001}{4\sqrt n} f(s^2)H_l(s).
$$
This proves the low signs for $E$ and
$$
 [E]_0\ge \frac{.000001}{4\sqrt n}h_k\,(s^2)^J(2-s^2)^M. \tag{6}
$$
Here $h_k$ is the multiplicity, multiplying $(s^2)^J$.

## 4. Finite comparison of the correction rows

Use the notation of [the analytic proof](window.md#row-weights-and-the-correction). From this point $b_l=[H_k^2]_l$ denotes the harmonic product coefficient in that proof, distinct from the edge weights in §2. Recall $B=T^2$, $D=(B-s^2 I)b$, and $W_n$ denotes the conjugated row sum. We prove (5) there for
$$
 .045\le\zeta\le2g-5\mu,\qquad \varepsilon=.0012 .
$$
All indices here and below are even.

First record the finite perturbation estimate used also in §5. At $z=l/n$ put
$$
 a_n(z)=z/(1+2z-2w),\quad b_n(z)=(1+z-2w)/(1+2z-2w),
 \qquad R_n(z)=\frac{b_{l+2}}{b_l}
 =\frac{z+w}{z+2w}\frac{1+z-2w}{1+z-w}
 \frac{(2+2g+z-4w)(2g-z)}{(1+2g+z)(1+2g-z-4w)} .
$$
The four products used in the three conjugated weights are
$$
 \frac{a_n(z)a_n(z-w)}{R_n(z-2w)},\quad
 a_n(z)b_n(z-w),\quad b_n(z)a_n(z+w),\quad
 b_n(z)b_n(z+w)R_n(z).
$$
For centers $z\ge.045$ compare each product to its $w=0$ value on either disk
$$
 \text{radius }\mu/2\text{ if }2g-z\ge3\mu,\qquad
 \text{radius }3.6\mu\text{ if }2g-z\ge5\mu .
$$
The Taylor norm of the **relative** difference is at most $.00006$. Indeed each product has at most twelve affine factors counting reciprocals. The factor involving $2g-z$ has shift at most $2w$ and absolute denominator margin at least $1.4\mu$. The others have shifts at most $6w$ and denominator margins above $.04$. For an affine factor the margin means its absolute central value minus radius times absolute slope, so the reciprocal norm is bounded by the inverse margin. Expanding each perturbed ratio by a geometric series gives a bound for the relative difference of
$$
 (1-2w/(1.4\mu))^{-1}(1-6w/.04)^{-11}-1<.00006 .
$$
The limiting central products together have norm below 1 on either disk by direct expansion of $2z(1+z)/(1+2z)^2$.

On $.045\le z\le2g-3\mu$, use radius $\mu/2$. Formula (4) in [window.md](window.md) and its geometric norm bounds give
$$
 X=W-S>.003,\quad W<7,\quad
 \lambda_\pm<.38,\quad 1+B_{.5}<10,\quad
 W(z+\mu/2)-W(z)<.25 X .
$$
For the upper bound on $W$ use $z\le2g$, $2g-z\ge3g^2/9$ and $(1+z)^2\le(1+2g)^2$. For the last estimate divide $X(z+\mu/2)$ by $X(z)$ and bound the ratio by
$$
 (1+.00034/.045)^2(1+.00034)^2/((1-1/6)(1-.00034)).
$$
The perturbation bound yields $|W_n-W|_{\mu/2}<.0006$. Hence $D_l/b_l=W_n(z)-s^2\ge X-.0006>0$. A shift of size $2w$ changes $W_n$ in absolute value by at most
$$
 (4w/\mu)(.25X+.0006)<.00006(X-.0006)
$$
by expanding its Taylor series with the constant term removed. Consequently
$$
 (BD)_l/D_l\ge (1-.00006) W_n(z)\ge W(z)-.0012 .
$$

At the upper end put $z_0=2g-3\mu-2\cdot10^{-8}$. For $z_0\le z\le2g$ retain only the left shift in $(Bb)_l/b_l$, with the convention that $R_n$ above uses the actual $w$. The scalar checker verifies
$$
 \frac{(Bb)_l}{b_l}
 \ge\left(\frac{z_0-10^{-8}}{1+4g}\right)^2
 \frac{(1+2g+z_0-2\cdot10^{-8})(1-2\cdot10^{-8})}
      {(2+4g)(3\mu+4\cdot10^{-8})}
 > S+W(2g-5\mu).
$$
This follows by bounding the first two factors in $R_n(z-2w)$ by one. The inequality $(Bb)_l\ge(S+W(2g-5\mu))b_l$ continues beyond $2k$ since $b$ vanishes there. Thus $D_l\ge0$ in this range, and for $z\ge2g-3\mu$ every one-step input row of $B$ is in the range. It follows that
$$
 (BD)_l=(B^2b-s^2Bb)_l\ge W(2g-5\mu)(Bb)_l\ge W(2g-5\mu)D_l.
$$
Together with monotonicity of $W$ this proves the required finite comparison. Equations (6) and (7) of [window.md](window.md) now apply with $.0012$ subtracted from all $w_i$ in (7), as verified by **scalar**. This gives the entire high-index estimate.

## 5. Effective local induction

For $.05\le z\le2g-5\mu$ use radius $3.6\mu$ in the perturbation bound, and retain all definitions of the [local analytic estimates](window.md#local-analytic-estimates). Put
$$
 T_0=1+B_{3.6},\qquad e=.00006 T_0,\qquad e'=.00016 T_0.
$$
The checker verifies $3.6\lambda_\pm<1$, $T_0<20$ and $X-e>.001$. The sum of the Taylor norms of the errors in the three weights is bounded by $e$. On disks of radius at most $3.21\mu$ the corresponding sum for the derivatives, multiplied by $\mu$, is at most $e'$, by the norm loss bound $\mu e/(.39\mu)$ for differentiation. The latter follows termwise by convexity of powers. In particular $f_0=W_n-s^2$ has initial norm less than 22, and $D_l/b_l>.001$.

Use the same eight blocks but start at radius $2AM/n$, decreasing by $Ah=2Aw$ at each iteration. Each block $i$ thus uses radii at most $b_i\mu$. In both local alternatives of the earlier proof use the replacements
$$
 V_b\mapsto V_b+e,\quad B_b\mapsto B_b+e,\qquad
 L_b\mapsto L_b+e',\quad C_b\mapsto C_b+e'.
$$
These include all errors, since $|W_n-W(z)|_{b\mu}\le V_b+e$. The earlier shift and product arguments now have no asymptotic errors. The adaptive interval test **local** covers the full rectangle $.06\le g\le.07802$, $5\le(2g-z)/\mu\le175$ as before.

* In the small norm case the checker proves (9) of [window.md](window.md) with the right side multiplied by $.997$ and the $w_a$ decreased by $.0012$. Thus the remaining cost is at most $22\cdot .997^{M/8}<.001$, since $M/8>4998$. This is absorbed by the lower bound on $D_l/b_l$.
* In the sign case take $\delta_i=.0001+.039i$ in (10) of [window.md](window.md). The initial ratio majorant $S_0$ there is at most $.0001$. In fact the inverse norm of $f_0$ is at most $1/(X-V_{3.2}-e)$ by geometric expansion, since $S\ge s^2$. Both shifted differences have a common coefficientwise majorant of norm at most $(2w/\mu)(L_{3.21}+e')$ using $2w<.01\mu$. The checker verifies the ratio of these last bounds, namely
$$
 (2w/\mu)(L_{3.21}+e')<.0001 (X-V_{3.2}-e).
$$
  This starts the induction. Each block then adds at most $.039$ to the ratio majorant, preserving positivity exactly as before.

This proves (3) of [window.md](window.md) throughout the middle. Since $2J/n<.005$, multiplication by $B^J$ and the low signs of §3 complete the coefficient proof for $E$.

## 6. Quotient

The Delsarte polynomial $P$ satisfies $[P]_0=s[E]_0$ and $P(1)\le6d^M h_k^2$. By (6), $s>.45$, $s^2>.2$, and $J<jM+1$,
$$
 \frac{P(1)}{[P]_0}
 \le 3\cdot10^8\sqrt n\, h_k
 \exp\left(-M\left[j\log(s^2)+\log((2-s^2)/d)\right]\right).
$$
The multiplicity formula gives $h_i/h_{i-1}<20$ for $k_0\le i\le k$. Thus $h_k/K_{k_0-1}(1)\le20^{\alpha n+2}$. Finally, using (1), the checker verifies throughout the range of $g$
$$
 (\mu-8/N)\left[j\log(S-4(\alpha+1/N))+\log((2-S)/d)\right]
 -(\alpha+2/N)\log20-\frac{\log(3\cdot10^8\sqrt N)}N>c.
$$
All substitutions remain valid for $n\ge N$, since $M/n\ge\mu-8/N$ and the last cost decreases with dimension. This gives the claimed strict bound.
