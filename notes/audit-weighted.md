# Audit of the weighted Levenshtein projection bound

The logarithmic weight yields a multiplicative factor of $2/e^2+o(1)$ relative to the ordinary Levenshtein projection bound. The sign proof is uniform over all separations. It uses only a fixed-size region in the rescaled radial variables. The same proof applies to Levenshtein polynomials at interior angles and therefore to the angle-optimized projection comparison. The packing exponent is unchanged.

## Projection and positivity

Use unit balls and let $F$ be an angular polynomial with nonnegative Gegenbauer coefficients and positive constant coefficient $F_0$. For fixed $s<1/2$, set $m=n-1$, $R_0=\sqrt{2/(1-s)}$, $R=R_0e^{D/(2m)}$, and $w(r)=\log(R/r)$ for $0<r<R$, with $w=0$ for $r\ge R$. The value at $r=0$ can be assigned arbitrarily. Both $w$ and $w^2$ are integrable over $\mathbb R^n$.

For every finite set of packing centers, the Gegenbauer addition theorem bounds the weighted angular form at a test point $y$ below by $F_0(\sum_i w(|x_i-y|))^2$. If the integral of each off-diagonal term over all $y$ is nonpositive, the integral of the angular form is bounded above by the number of centers times $F(1)\int w^2$. For centers inside $B_L$, Cauchy–Schwarz on the support in $B_{L+R}$ then gives
\[
 \frac{\#\{x_i\in B_L\}}{\operatorname{vol}(B_{L+R})}
 \le \frac{F(1)}{F_0}\frac{\int w^2}{(\int w)^2}.
\]
To bound the fraction of $B_L$ covered by a packing, apply the count bound to $B_{L+1}$. Let $v_n$ denote the unit ball volume. Since $\int w=v_nR^n/n$ and $\int w^2=2v_nR^n/n^2$, the unrestricted density bound is $2F(1)/(F_0 R^n)$. Its ratio to the ordinary projection bound $F(1)/(F_0 R_0^n)$ is $2e^{-Dn/(2m)}$.

At the endpoint in the proposed construction, write $\alpha=(n-3)/2$ and let $K_k(t)$ be the degree-$k$ Gegenbauer reproducing kernel at $1$ for the probability weight proportional to $(1-t^2)^\alpha$. It is a positive multiple of $P_k^{(\alpha+1,\alpha)}(t)$ by orthogonality under $(1-t)(1-t^2)^\alpha$. If $s$ is its largest zero, $p(t)=K_k(t)/(t-s)$ is a positive multiple of the degree-$k-1$ reproducing kernel at $s$ for this adjacent weight, by Christoffel–Darboux. Its expansion in the adjacent basis has positive coefficients by interlacing. Each adjacent basis polynomial is itself a positive multiple of a Gegenbauer reproducing kernel at $1$. Thus $F=K_kp$ has nonnegative Gegenbauer coefficients by the Schur product theorem. Reproduction gives $F_0=p(1)$ and
\[
 F(1)/F_0=K_k(1)=\binom{n+k-1}{n-1}+\binom{n+k-2}{n-1}.
\]

## Uniform off-diagonal sign

For centers at distance $d\ge2$, write $r_1,r_2$ for the distances to the test point and $t=(r_1^2+r_2^2-d^2)/(2r_1r_2)$. In cylindrical coordinates about the line of centers, the altitude is $h=r_1r_2\sqrt{1-t^2}/d$ and the determinant from $(r_1,r_2)$ to axial coordinate and altitude is $r_1r_2/(dh)$. Thus the volume element is a positive constant times $(r_1r_2)^{n-2}(1-t^2)^{(n-3)/2}dr_1dr_2$ on the triangle domain $-1<t<1$. After setting $a=m\log(R/r_1)$, $b=m\log(R/r_2)$, $u=a+b$, and $\eta=D-2m\log(d/2)\le D$, the sign to check is the sign of
\[
 \iint_{a,b\ge 0,\ -1<t<1} ab e^{-u}(t-s)\psi(t)\,da\,db,
 \qquad t=\cosh((a-b)/m)-(1-s)e^{(u-\eta)/m}.
\]
Here $\psi(t)$ is the angular factor after dividing by $t-s$, multiplying by the Jacobi weight $(1-t^2)^{(n-3)/2}$ and normalizing at $s$. In particular $\psi$ is nonnegative.

For $u\ge0$, $\cosh((a-b)/m)-1\le (e^{u/m}-1)/2$. Consequently
\[
 t-s\le (1-s)(1-e^{-\eta/m})-
 \big((1-s)e^{-\eta/m}-1/2\big)(e^{u/m}-1).
\]
When $\eta\le0$ this is nonpositive everywhere. For $0\le\eta\le D$ and $s$ bounded away from $1/2$, the coefficient in parentheses is bounded below by a positive constant for large $n$. The first term is at most $(1-s)D/m$. Thus all positive contributions have $u\le M$ for some fixed $M$, uniformly in $\eta$ and $n$. At finite $n$, if $(1-s)e^{-D/m}>1/2$, a sufficient cutoff is
\[
 M\ge m\log\!\left(1+\frac{(1-s)(1-e^{-D/m})}{(1-s)e^{-D/m}-1/2}\right).
\]
A tighter finite cutoff comes from $E(u)=\cosh(u/m)-s-(1-s)e^{(u-D)/m}$, which also bounds $t-s$ for all $\eta\le D$. Under the same coefficient condition $E$ is strictly decreasing on $u\ge0$, so $E(M)\le0$ suffices. A finite verifier can discard the contribution outside the chosen cutoff. It must still account for the triangle domain inside its quadrature region. If the retained region lies in $-1<t<1$ and $1+(t-s)(\log\psi)'(t)>0$ there, its integral is largest at $\eta=D$ because $t$ increases with $\eta$. This is an optional shortcut for the parameter check.

On $u\le M$, uniformly in $\eta\in[0,D]$, we have $m(t-s)/(1-s)=\eta-u+O_M(1/m)$. For large $n$ the entire triangle $a,b\ge0$, $u\le M$ lies in $-1<t<1$. If $\psi(s+z/m)\to1$ uniformly on compact $z$-intervals, the normalized integral over it converges uniformly to
\[
 \frac16\int_0^M u^3e^{-u}(\eta-u)\,du.
\]
The ratio of the fourth and third truncated exponential moments tends to $4$. For each fixed $D<4$, enlarge $M$ until this ratio exceeds $D$. This proves negativity uniformly in $\eta$ on the compact region and hence nonpositivity over the full domain. No domination of the discarded negative contribution is required. Taking $D\uparrow4$ gives the factor $2/e^2$ in the limit superior.

## Local Jacobi estimate at endpoint and interior angles

Here are details of the common local limit. For $\alpha_n,\beta_n=n/2+O(1)$ and $k/n\to\kappa>0$, the largest zero $r_n$ of $P_k^{(\alpha_n,\beta_n)}$ tends to
\[
 \sigma=\frac{2\sqrt{\kappa(1+\kappa)}}{1+2\kappa}.
\]
Indeed, the orthonormal Jacobi recurrence has diagonal entries $O(1/n)$ and off-diagonal entries tending to $a(v)=\sqrt{v(1+v)}/(1+2v)$ when their index divided by $n$ tends to $v$. This follows by substitution in the recurrence formula, uniformly through index $k$. The largest zero is the largest eigenvalue of the truncated recurrence matrix. Its upper limit is at most $2a(\kappa)$ by row sums and the monotonicity of $a$. A unit vector constant on the last $\lfloor\sqrt n\rfloor$ coordinates gives the matching lower limit through its Rayleigh quotient.

Write $P=P_k^{(\alpha_n,\beta_n)}$ and $U_n(z)=mP(r_n+z/m)/P'(r_n)$. By the Jacobi differential equation, $U_n$ converges in $C^2$ on compact intervals to the solution of
\[
 U''-\frac{\sigma}{1-\sigma^2}U'+\frac{\kappa(1+\kappa)}{1-\sigma^2}U=0,\qquad U(0)=0,\quad U'(0)=1.
\]
The discriminant vanishes by the formula for $\sigma$, so $U(z)=ze^{c z}$ with $c=\sigma/(2(1-\sigma^2))$. For the endpoint polynomial this directly gives $p(r_n+z/m)/p(r_n)\to e^{c z}$. The normalized weight tends to $e^{-2c z}$, proving the asserted flat limit for $\psi$.

The interior argument uses the usual Levenshtein polynomials on $[t_{k-1}^{1,1},t_k^{1,0}]$ and $[t_k^{1,0},t_k^{1,1}]$, where $t_j^{a,b}$ is the largest root in the corresponding adjacent Jacobi basis. The polynomials are positive multiples of $(t-s)C(t,s)^2$ and $(1+t)(t-s)C(t,s)^2$ respectively, with $C$ the degree-$k-1$ reproducing kernel in the $(1,0)$ and $(1,1)$ basis respectively. [Standard intervals and polynomials](https://pure.tue.nl/ws/portalfiles/portal/2152866/200210490.pdf#page=23).

These intervals have length $O(1/n)$ when $k/n\to\kappa>0$. To see this, anchor the preceding local limit at $r_n=t_k^{1,0}$ and use the exact lowering relation for $P=P_k^{(\alpha_n,\beta_n)}$ and $Q=P_{k-1}^{(\alpha_n,\beta_n)}$,
\[
 Q(t)=A_n(t)P(t)+B_n(t)P'(t),\quad
 A_n(t)=\frac{k[(2k+\alpha_n+\beta_n)t-(\alpha_n-\beta_n)]}{2(k+\alpha_n)(k+\beta_n)},\quad
 B_n(t)=\frac{(2k+\alpha_n+\beta_n)(1-t^2)}{2(k+\alpha_n)(k+\beta_n)}.
\]
Locally $A_n\to 2\kappa\sigma/(1+2\kappa)$ and $mB_n\to b=2(1-\sigma^2)/(1+2\kappa)>0$. In the same normalization as $U_n$, $Q$ therefore tends to $e^{cz}(\sigma z+b)$. The Christoffel transform at $-1$ gives $(1+t)P_{k-1}^{(\alpha_n,\beta_n+1)}(t)$ proportional to $P(t)-[P(-1)/Q(-1)]Q(t)$. The ratio in brackets tends to a strictly negative number, so its local limit has one simple negative zero. Interlacing puts $t_{k-1}^{1,1}$ below $r_n$, within $O(1/n)$ by this local zero. The three-term recurrence gives $P_{k+1}^{(\alpha_n,\beta_n)}$ in the same normalization a local limit proportional to $e^{cz}(\sigma z-b)$. This has a simple positive zero, which by interlacing must be the new largest zero. Finally $t_k^{1,1}$ lies between $t_k^{1,0}$ and $t_{k+1}^{1,0}$ by the same Christoffel transform and interlacing. This proves both interval length estimates.

For the Christoffel–Darboux formula for $C$ in either adjacent basis, use $P,Q$ from that basis, and let $r_n$ now be the largest zero of its $P$. The preceding interval estimates give $s=r_n+z_0/m$ with bounded $z_0$. Along any subsequence with $z_0$ convergent, the local functions at $s+z/m$ are proportional to
\[
 U(z)=(z+z_0)e^{c(z+z_0)},\qquad V(z)=A U(z)+b U'(z),
\]
using the same joint normalization for $P$ and $Q$. The Christoffel–Darboux numerator is proportional to $U(z)V(0)-V(z)U(0)=bz e^{c(z+2z_0)}$, whose derivative at zero is positive and bounded away from zero on bounded $z_0$ sets. The quotient by $z$ converges uniformly, including at zero by $C^1$ convergence of the numerator. Hence $C(s+z/m,s)/C(s,s)\to e^{cz}$ uniformly, independently of the subsequential $z_0$ limit. The spherical Jacobi weight cancels the square of this limit. The factor $(1+t)/(1+s)$ in the even case tends to one.

For the fully optimized ordinary Levenshtein comparison, choose $s_n$ minimizing $((1-s)/2)^{n/2}L(n,s)$ over $0\le s\le1/2$, with $L(n,s)$ the standard piecewise Levenshtein function. The monotonicity and endpoint design dimensions of $L$, together with Stirling's formula and the largest-root limit above, give the classical exponent as a function of $s$ along any sequence converging in $(0,1/2]$. It has its unique minimum at $s=\cos(62.997\ldots^\circ)<1/2$. Sequences with $s\to0$ cannot minimize because $L(n,s)\ge1$ already gives a weaker exponential rate there. Thus $s_n$ lies in the range of the uniform sign proof and the interior estimate. The optimized comparison meant here is $\inf_s ((1-s)/2)^{n/2}L(n,s)$, which should be identified explicitly when comparing to another finite-dimensional implementation. [Cohn–Zhao, Proposition 2.1 and §2](https://arxiv.org/pdf/1212.5966#page=3) · [Sardari–Zargar, Corollary 3.9](https://arxiv.org/pdf/2001.00185#page=14).

## Optimality within the limiting radial model

For a fixed nonnegative radial profile $W(a)$ in the rescaled variable, normalize $\mathbb E[W(A)]=1$ for $A\sim\mathrm{Exp}(1)$ and write $q=\mathbb E[AW(A)]$. The flat limiting sign permits at most $D=2q$ and the limiting multiplicative cost is $e^{-q}\mathbb E[W(A)^2]$. If $q\ge2$, set $g(A)=(A-q+2)_+$. Then $\mathbb E[Wg]\ge2$ and $\mathbb E[g^2]=2e^{-q+2}$, so Cauchy–Schwarz gives cost at least $2/e^2$. Equality is attained by $W=e^{q-2}g$. If $1\le q\le2$, take $g(A)=1+(q-1)(A-1)$ instead. The cost is at least $(1+(q-1)^2)e^{-q}$, which decreases to $2/e^2$ on this interval. If $q\le1$, Jensen gives cost at least $1/e$. Thus $W(a)=a$ is optimal in this limiting model. This variational statement is restricted to fixed profiles in the flat scaling regime.

## Literature and scope

Sardari and Zargar already allow general radial weights in Proposition 3.8, and their Remark 26 proposes optimizing that choice. Zargar obtains the factor $(1+o(1))/e$ in Theorem A of his follow-up and states optimality for characteristic functions of enlarged balls. The logarithmic profile attains $2/e^2\approx0.27067$ instead of $1/e\approx0.36788$ against the same-form Levenshtein projection comparison. Using a characteristic function corresponds to $W(a)=1$ in the limiting calculation. The weighted improvement is an optimization within this construction, and the newer exponential Cohn–Elkies asymptotics already give a stronger unrestricted large-dimension bound. [Sardari–Zargar, Proposition 3.8 and Remark 26](https://arxiv.org/pdf/2001.00185#page=13) · [Zargar, Theorem A](https://arxiv.org/pdf/2407.10697#page=6) · [OpenAI, Chapter 1](https://openai.com/index/ten-advances-in-mathematics/).
