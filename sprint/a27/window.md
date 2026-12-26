# A squared Gegenbauer polynomial with a tilted weight

**Theorem.** Suppose $k/n\to g\in[.060,.078]$. Put
$$
 \sigma=\frac{2\sqrt{g(1+g)}}{1+2g},\quad S=\sigma^2,\quad
 \mu=\frac{g^2}{9},\quad j=\frac{S}{2-S}+.0001,\quad d=1.10,
 \qquad c(g)=\mu\log\frac{S^j(2-S)}{d}.
$$
For any $s=s_n\to\sigma$, the spherical code size in dimension $n$ obeys
$$
 \limsup_n\frac{\log A(n,s)}n
 \le (1+g)\log(1+g)-g\log g-c(g),\qquad c(g)>.00012.
$$
This includes the moving threshold at the largest zero of $K_{k-1}$. In particular the code bound there is at most $e^{-.00012 n}K_{k-1}(1)$ for all sufficiently large $n$. The threshold dimension is unspecified. The [numerical checks](window.py) and [output](window.log) give the following consequences.
$$
 \limsup_n \frac{\log_2 A(n,1/2)}n<.401158311,\qquad
 \limsup_n\frac{\log_2\Delta_n}n<-.599242331.
$$
Use $g=1/\sqrt3-1/2$ for the first. For the second take $g=.062161343$, $s=\sigma<1/2$, and add $\tfrac12\log((1-\sigma)/2)$ in natural logarithms by [ordinary projection](README.md#exponent-conversion). These are explicit improvements on the classical Jacobi asymptotics. More powerful constructions already exist, as discussed in [the earlier review](../a23/README.md).

The new polynomial uses one squared Gegenbauer polynomial without dividing by any of its roots. A power of $t^2$ slightly tilts the low-index integral toward the region above the largest zero. On middle indices I adapt the [a06 analytic argument](../a06/exponential.md). The input there now has an explicit local formula, so the truncation of the reproducing kernel is unnecessary. The high correction is estimated using a product of local lower bounds.

## Polynomial

Use $H_i=h_iG_i$, the coefficient notation $[\,\cdot\,]_l$, and the stochastic tridiagonal matrix $T$ of multiplication by $t$ in [powers.md](../a06/powers.md). Denote spherical coordinate measure by $d\nu$. In particular $\int H_i^2\,d\nu=h_i=H_i(1)$ and $[f]_l=h_l^{-1}\int fH_l\,d\nu$. Throughout $s$ is eventually in $(0,1)$.

Take
$$
 M=8\lfloor \mu n/8\rfloor,\quad J=\lceil j M\rceil,\quad
 E(t)=t^{2J}(t^2-s^2)\big[(2-t^2)^M+d^M(1+t^{6M})\big]H_k(t)^2,
 \qquad P(t)=(t+s)E(t).
$$
Thus $P\le0$ on $[-1,s]$. I prove that $E$ has nonnegative coefficients in the $H$ basis, with
$$
 \liminf_n n^{-1}\log([E]_0/h_k)
       \ge\mu\log(S^j(2-S)). \tag{1}
$$
This suffices since $t+s$ also has nonnegative coefficients, $[P]_0=s[E]_0$ by parity, and $P(1)\ll d^M h_k^2$. The usual sum over ordered code pairs gives $A(n,s)\le P(1)/[P]_0$. Stirling's formula gives the same entropy rate for $h_k$ and $K_{k-1}(1)$.

## Low indices by a one-sided integral

For fixed $t\in(\sigma,1)$ define
$$
 \Phi(t)=\lim_n n^{-1}\log\left(
 \frac{H_k(t)^2}{h_k}(1-t^2)^{(n-3)/2}\right).
$$
Then the convergence is uniform on compact subintervals,
$$
 \Phi(\sigma+)=0,\qquad
 \Phi'(t)=-\frac{\sqrt{(1+2g)^2t^2-4g(1+g)}}{1-t^2}.
 \tag{2}
$$
Here is a derivation. The top zero tends to $\sigma$ by the symmetric recurrence argument in [powers.md](../a06/powers.md). Thus $p_n=H_k'/(nH_k)$ and its first derivative are bounded on each $[t_0,1]$ for $t_0>\sigma$, by writing the log derivative as a sum over roots. The Gegenbauer equation gives
$$
 (1-t^2)(p_n^2+p_n'/n)-(1-1/n)t p_n+k(k+n-2)/n^2=0.
$$
By Arzelà–Ascoli, every subsequence has a uniformly convergent further subsequence. Each limit solves the quadratic with the root bounded at 1. This root is unique by continuity, since the two branches do not meet on $[t_0,1)$. Integrating from $1$ yields existence of $\Phi$ and its stated derivative. Also $\Phi(t)-\tfrac12\log(1-t^2)$ tends to $(1+g)\log(1+g)-g\log g$ as $t\uparrow1$. With $a=1+2g$ and $v=\sqrt{1-S/t^2}$, the expression
$$
 a\,\operatorname{arctanh}v-\operatorname{arctanh}(av)
$$
has exactly this derivative and endpoint normalization, using $1-a^2v^2=(a^2-1)(1-t^2)/t^2$. It tends to zero at $\sigma$. This proves (2). The normalization constant in $d\nu$ is subexponential by the beta integral.

For all sufficiently large $n$ and every even $l\le .055n$, $H_l(s)>0$ and $H_l(t)\ge H_l(s)$ for $s\le t\le1$. Its largest zero for $l>0$ stays a fixed distance below $s$, by interlacing and the root limit at degree ratio $.055$. Uniformly for $|t|\le s$,
$$
 |H_l(t)|\le C H_l(s).
$$
Indeed, for $l>0$ the quantity $H_l(t)^2+(1-t^2)H_l'(t)^2/(l(l+n-2))$ is increasing on $[0,1]$, by differentiating and using the differential equation. At $s$ the logarithmic derivative is $O(l)$ by the fixed gap. For $l=0$ the assertion is immediate.

Consider each weight $w(t)$ separately among $t^{2J}(2-t^2)^M,t^{2J},t^{2J+6M}$. All are even, nonnegative, and increasing on $[0,s]$ for large $n$, since $J/M\to j>S/(2-S)$. In the integral of
$$
 (t^2-s^2)w(t)H_k(t)^2H_l(t)\,d\nu(t)
$$
the possible negative part is at most $C w(s) h_k H_l(s)$. On a fixed interval strictly to the right of $\sigma$, the contribution is at least $e^{\epsilon n} w(s)h_k H_l(s)$ for some fixed $\epsilon>0$. To see this, $\Phi(t)+\lim n^{-1}\log(w(t)/w(s))$ is zero at $\sigma$ by right continuity, and has strictly positive right derivative there by (2). For the first weight the derivative is $2\mu(j/\sigma-\sigma/(2-S))$. The other two are also positive. Choose a compact interval on which the limiting exponent is strictly positive and use uniform convergence, $t^2-s^2$ bounded away from zero there, and the monotonicity of $H_l$. There is no negative contribution for $|t|>s$. All estimates are uniform in $l$. This proves the low-index assertion, including (1) by the first weight at $l=0$. Odd coefficients vanish.

## Row weights and the correction

Write $B=T^2$, $b_l=[H_k^2]_l$ and $D=(B-s^2 I)b$. All subsequent row indices are even. Then $b_l>0$ through $2k$ and is zero afterwards. It suffices to prove
$$
 \big[(2I-B)^M D+d^M(I+B^{3M})D\big]_l\ge0
 \qquad (z=l/n\ge .05). \tag{3}
$$
Indeed the remaining multiplication by $B^J$ is nonnegative, and $2J/n<.005$ for large $n$ since $j<.15$ and $\mu<.00068$.

On compact subintervals of $0<z<2g$ conjugate $B$ by $b$ by applying it to $b_l f(l/n)$ and dividing by $b_l$. Its three weights at $z-2/n,z,z+2/n$ converge respectively to
$$
 W_-=\alpha^2/R,\qquad W_0=2\alpha(1-\alpha),\qquad W_+=(1-\alpha)^2 R,
 \quad
 \alpha=\frac z{1+2z},\quad
 R=\frac{(2+2g+z)(2g-z)}{(1+2g+z)(1+2g-z)}.
$$
This is (21) in [explicit.md](../a06/explicit.md) at $i=j=k$. In fact $b_{l+2}/b_l$ is exactly
$$
 \frac{l+1}{l+2}\frac{n-2+l}{n-1+l}
 \frac{(n-2+k+l/2)(k-l/2)}
      {(n/2+k+l/2)((n-4)/2+k-l/2)}.
$$
Hence these convergences are locally analytic, including convergence in Taylor coefficient norms on every sufficiently small disk. The limiting sum $W=W_-+W_0+W_+$ satisfies
$$
 X(z):=W(z)-S=
 \frac{z^2(1+z)^2}
 {(1+2g)^2(2g-z)(1+2g-z)(1+2g+z)(2+2g+z)}. \tag{4}
$$
In particular $X>0$ and $W$ has nonnegative Taylor coefficients about every real center in $(0,2g)$. Pair the denominator factors as $(1+2g)^2-(1+z)^2$ and $(1+2g)^2-z^2$ and use the geometric series.

$D$ is positive away from the low region. For $l/n\ge.045$, $D_l>0$ through $2k+2$ and $D_l=0$ beyond for all sufficiently large $n$. Indeed $D_l/b_l\to X(z)>0$ in the interior, and for $l/n\to 2g$ through the last nonzero index, $D_l/b_{l-2}\to(2g/(1+4g))^2>0$ by the exact ratio. Moreover $(BD)_l/D_l\to W(z)$ on compact interior intervals, and tends to infinity at the upper end by the same ratio. Therefore for any $\zeta$ in a compact subinterval of $[.045,2g)$ and fixed $\varepsilon>0$,
$$
 (BD)_p\ge (W(\zeta)-\varepsilon) D_p\quad(p/n\ge\zeta) . \tag{5}
$$
Here $W$ is increasing, and the assertion is uniform by subsequences. Above the support of $D$ it follows by nonnegativity in neighboring rows.

Put $z_*=\min(z,2g-5\mu)$ and
$$
 w_i=W(z_*-i\mu/2),\qquad 1\le i\le12.
$$
All these arguments are at least $.05-6\mu>.045$. For $(i-1)M/4\le q<iM/4$ every input row of $B^q$ at $l$ lies at scaled index at least $z_*-i\mu/2$. Apply (5) there to obtain
$$
 (B^{q+1}D)_l\ge (w_i-\varepsilon)(B^qD)_l.
 \tag{6}
$$
All these terms are nonnegative. In particular
$$
 (B^{3M}D)_l\ge \left(\prod_{i=1}^{12}(w_i-\varepsilon)\right)^{M/4}D_l.
$$

For $z\ge 2g-5\mu$ the scalar check gives
$$
 (1+2/w_4)^4<d^4\prod_{i=5}^{12}w_i. \tag{7}
$$
It still holds with each $w_i$ replaced by $w_i-\varepsilon$ for small enough $\varepsilon$. To bound $(2I-B)^M D$ in absolute value expand the binomial. For each term $B^qD$ with $0\le q\le M$, compare to $B^{3M}D$ by using (6) from $q$ up to $M$ with $w_4-\varepsilon$ and then all eight remaining groups. The total relative factor is at most
$$
 \left(1+\frac{2}{w_4-\varepsilon}\right)^M
 \left(\prod_{i=5}^{12}(w_i-\varepsilon)\right)^{-M/4}<d^M.
$$
This comparison holds also when $(B^{3M}D)_l=0$, since then all terms vanish. This proves (3) at the high end.

## Local analytic estimates

We are left with $.05\le z\le2g-5\mu$. Use the Taylor norm $|f|_r=\sum |f_i|r^i$ for the germ centered at the indicated real $z$. Write $W_{n,\pm},W_n$ for the two off-center weights and the row sum of the conjugate of $B$. Set $h=2/n$ and
$$
 U f=(2-W_n)f-\sum_\pm W_{n,\pm}(f(\cdot\pm h)-f),\qquad
 f_0=W_n-s^2 .
$$
Thus $[(2I-B)^M D]_l=b_l(U^Mf_0)(z)$. The rational functions act on the same parity at all stages. For $r'=r-Ah\ge0$ with $A\ge1$ we have
$$
 |f(\cdot\pm h)-f|_{r'}\le A^{-1}(|f|_r-|f|_{r'})
 \tag{8}
$$
by the binomial theorem and convexity in the radius.

The following quantities bound the limiting norms at radius $b\mu$, now using $b$ as a scalar radius parameter in $[0,3.2]$.
$$
\begin{aligned}
 V_b&=W(z+b\mu)-W(z), & L_b&=\mu W'(z+b\mu),\\
 \lambda&=\mu\left(\frac4{1+2z}+\frac1{2g-z}+\frac1{1+2g-z}
             +\frac1{1+2g+z}+\frac1{2+2g+z}\right),\\
 \lambda_-&=\lambda+2\mu/z,\qquad &
 \lambda_+&=\lambda+2\mu/(1+z),\\
 B_b&=\sum_\pm \frac{W_\pm}{1-b\lambda_\pm},&
 C_b&=\sum_\pm \frac{\lambda_\pm W_\pm}{(1-b\lambda_\pm)^2}.
\end{aligned}
$$
By (4), $V_b$ and $L_b$ are exactly $|W-W(z)|_{b\mu}$ and $\mu |W'|_{b\mu}$. The last two majorize $\sum_\pm|W_\pm|_{b\mu}$ and $\mu\sum_\pm|W_\pm'|_{b\mu}$. Indeed $\lambda_\pm/\mu$ are sums of absolute normalized slopes of all linear factors in $W_\pm$, counting reciprocals. The product of their geometric majorants is bounded coefficientwise by the single geometric series with the summed slope. The checker verifies $3.2\lambda_\pm<1$. These bounds apply to the finite weights with $o(1)$ errors, uniformly by the exact rational formulas. All limiting and finite poles stay outside the disks by a fixed margin since $z\ge .05$ and $2g-z\ge5\mu$. Uniform convergence on a slightly larger disk gives convergence in the required norms by Cauchy's inequality.

Divide the $M$ iterations into eight blocks of length $M/8$. Start at radius $2A\mu$ and decrease by $Ah$ per step. The final radius is nonnegative. The starting radius of block $i$, numbered from 1, is at most $b_i\mu+O(1/n)$ with $b_i=2A(9-i)/8$. The $O(1/n)$ is harmless by the strict margins and uniform analytic convergence. The checker proves at least one of the following alternatives at every point.

### Small norm

For some $A=1$ or $1.3$, set
$$
 C_i^*=\max\big(|2-W(z)|+V_{b_i},B_{b_i}/A\big).
$$
The tested condition is
$$
 \prod_{i=1}^8 C_i^* < d^8 \max\left(1,\left(\prod_{a=1}^{12}w_a\right)^2\right). \tag{9}
$$
Indeed, for a step in block $i$, (8) gives
$$
 |Uf|_{r'}\le (|2-W(z)|+V_{b_i}) |f|_{r'}
       +(B_{b_i}/A)(|f|_r-|f|_{r'})+o(1)|f|_r
 \le(C_i^*+o(1))|f|_r.
$$
Iterating and using boundedness of the initial norm gives
$$
 |(U^M f_0)(z)|\ll \left(\prod_{i=1}^8(C_i^*+o(1))\right)^{M/8} .
$$ Since $D_l/b_l$ is bounded below by a positive constant here, (6) and (9) prove (3) for sufficiently small $\varepsilon$.

### Positive sign

Now take $A=1.6$ and $\delta_i=.039 i$. At each block $i$ use $b=b_i$, $\delta=\delta_i$. The tests are $V_{b_1}<X(z)$ and
$$
 H=2-W(z)-V_b-B_b\delta>0,\quad
 (1+\delta)B_b< A H,\quad
 (1+\delta)(L_b+C_b\delta)<.156H . \tag{10}
$$
Write $f_a=U^a f_0$ and track the two ratios
$$
 Q_{a,\pm}=\frac{f_a(\cdot\pm h)}{f_a}-1,\qquad
 S_a(r)=\sum_{m\ge0}\max_\pm |[\xi^m]Q_{a,\pm}(z+\xi)|\,r^m .
$$
The first test makes $f_0$ invertible in the initial normed algebra by the geometric series, since its limiting central value is $X(z)$. Its derivatives are bounded there, so $S_0(2A\mu)=O(h)$. Assuming $S_a(r)\le\delta$, set
$$
 \mathcal H_a=2-W_n-\sum_\pm W_{n,\pm}Q_{a,\pm}.
$$
Then $f_{a+1}=\mathcal H_a f_a$, $\mathcal H_a(z)>0$ and $|\mathcal H_a^{-1}|_r\le 1/H+o(1)$ by (10). The next ratios exist analytically on the smaller disk and satisfy
$$
 Q_{a+1,\pm}=Q_{a,\pm}+
 (1+Q_{a,\pm})\frac{\mathcal H_a(\cdot\pm h)-\mathcal H_a}{\mathcal H_a}.
$$
Use the coefficientwise maximum **inside** the defining sum of $S_a$. Indeed, if $G(\xi)$ majorizes each of several Taylor series coefficientwise in absolute value, then $G(\xi+h)-G(\xi)$ majorizes all their differences at both shifts, by the binomial theorem. The same majorant at $\xi+h$ works for all shifted series. These bounds are simultaneous at each coefficient, as required for the maximum.

Apply this observation in the last numerator. Differencing $W_n$ and the two off-center weights first, with shifted ratios bounded by $S_a(r)$, costs at most $(h/\mu)(L_b+C_b\delta+o(1))$. Differencing the ratios costs at most $(B_b+o(1))(S_a(r)-S_a(r'))/A$ by (8) applied to their common majorant. Thus
$$
 S_{a+1}(r')\le S_a(r')+
 \left(\frac{1+\delta}{H}+o(1)\right)\left(
 \frac h\mu(L_b+C_b\delta)+\frac{B_b}{A}(S_a(r)-S_a(r'))
 \right)
 \le S_a(r)+ c_i h/\mu
$$
for some $c_i<.156$ by (10), absorbing all uniform errors. The cost over a whole block is at most $c_i/4<.039$, using $Mh\le 2\mu$. The strict margin absorbs the initial $O(h)$. Thus the induction closes in all eight blocks, and $f_M(z)>0$ since $f_0(z)>0$ and all $\mathcal H_a(z)>0$. This also proves (3).

## Verifying the scalar and local conditions

Run the following from the project root using python-flint.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 9 venv/bin/python sprint/a27/window.py
~~~

The [checker](window.py) uses Arb intervals. It bisects $g\in[.060,.078]$ for the scalar inequalities including (7), with $w_4=W(2g-7\mu)$. The local tests cover the rectangle of $g$ and $u=(2g-z)/\mu\in[5,175]$ by bisections. This contains the required indices since $9(2g-.05)/g^2$ decreases on the given range with initial value 175. Write $c=2-gu/9$, so $z=gc$ and $2g-z=\mu u$. Then (4) becomes
$$
 X=\frac{9 c^2(1+z)^2}
 {(1+2g)^2 u(1+\mu u)(1+2g+z)(2+2g+z)}.
$$
The functions **excess** and **bounds** evaluate this expression, its shifted version at $z+b\mu$ by multiplying by the ratio of corresponding factors, and the scaled log derivative for $L_b$. In (9), $w_a=S+X$ evaluated at $u+a/2$. Acceptance requires a rigorous interval proof of either (9) or (10) throughout each terminal box. The finite cover provides uniform strict margins. This completes the proof.
