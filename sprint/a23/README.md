# Audit of fixed powers in the angular multiplier

**Verdict.** I found no gap in [the proof](../a06/powers.md) at commit 8a94222. The code and packing bounds follow for each fixed $m$ and $\gamma>0$, with the stated restriction on $\sigma$ for the packing assertion. The proof gives a Delsarte polynomial of degree $2k-1+4md$. The additive degree cost is independent of $n$.

**Sharp degree cost.** For the same base $F$ I obtain a [matching upper and lower bound](degree.md) for the least additive multiplier degree $D_m$ giving a factor $O(n^{-m})$. In the order of limits of this result, $n$ grows first and then $m$ grows. The proof gives $D_m=4(1+2\gamma)m+O_\gamma(m^{1/3}(\log m)^{2/3})$. I also give an exact scalar test for which fixed powers work. Their least multiplier degree grows as $m\log m$ up to constant factors.

I separately [audited the later exponential extension](exponential.md) and its explicit $10^{-9}$ estimate through f8bbec3, finding no gap. It uses a truncated binomial factor and a higher-degree correction.

The following points distinguish the scope of the results.

* The comparison is to the specific endpoint $K_{k-1}(1)$. Earlier work already gives an exponential saving against that endpoint. The interest here is the explicit low degree multiplier.
* [A limitation of this family](limits.md) proves that a single power $(1-t^{2d})^{2m}$ plus a constant cannot give an exponential saving even if **both** integers depend arbitrarily on $n$. For fixed $m,d$ the $n^{-m}$ order is best possible within this family. The proof does not cover arbitrary products or sums of such powers.
* [A different construction](path.md) gives another proof of the fixed-power comparison, including the bounded additive degree cost. Using the one-row construction of OpenAI, it gives estimates uniform in $1\le m\le\delta n$ and hence recovers a strict exponential gain for sufficiently small fixed $\delta>0$. This proof has no angular multiplier.

## Literature comparison

Throughout the comparison take logs to base $2$. Put $H(a)=(1+a)\log_2(1+a)-a\log_2 a$. Stirling's formula gives $\log_2 K_{k-1}(1)/n\to H(\gamma)$, the direct Kabatianskii–Levenshtein exponent for $\sigma$. Optimizing over spherical caps can already improve that comparison. See [OpenAI, Chapter 2, equations (9)–(11)](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=34), [Sardari and Zargar](https://link.springer.com/article/10.1007/s00208-023-02738-z), and [Cohn and Zhao](https://arxiv.org/pdf/1212.5966#page=3).

More strongly, [OpenAI, Chapter 2, Theorem 1.2 and Corollary 1.3](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=35) give strict savings for all fixed $0<\sigma<1$, even with the cap comparison. To see the consequence for the **moving** threshold $s_0$, take the one-row parameters $a=\gamma+C b$, $b>0$. The one-row spectral threshold is
$$
 2\Gamma(a,b)=\frac{2(a-b)(1+a+b)}{(1+2a)\sqrt{a(1+a)}} .
$$
Its value at $b=0$ is $\sigma$, and its derivative along this line is
$(C-2(1+2\gamma))/((1+2\gamma)^2\sqrt{\gamma(1+\gamma)})$ there. Choose $C>2(1+2\gamma)$. Then for fixed sufficiently small $b>0$, $2\Gamma(a,b)>\sigma$ and $H(a)-H(b)<H(\gamma)$, since $H(b)/b\to\infty$. Use any fixed threshold strictly between $\sigma$ and $2\Gamma(a,b)$. Eventually $s_0$ is below it, since the largest zeros of the Jacobi endpoint polynomials tend to $\sigma$. This proves $A(n,s_0)\le 2^{-\Omega_\gamma(n)} K_{k-1}(1)$ directly from the published construction. [Salmon, Theorem 1.1](https://arxiv.org/pdf/2610.21263#page=3) subsequently states an exact elliptic-integral formula for the limiting rate of the spherical Delsarte program.

For density, [OpenAI, Chapter 2, Corollary 1.4](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=36) already attains the Euclidean LP exponent $\tfrac12\log_2(2\pi/e)$, and the [Tanaka preprint](../../papers/tanaka-sprint.txt) claims a further strict unrestricted saving. Neither is used in this audit. No priority claim is implied for the multiplier or the path variant.

## Checks of the construction and coefficient identities

I use the equation numbers from [the audited argument](../a06/powers.md). With $\lambda=(n-2)/2$, $H_i=(\lambda+i)C_i^\lambda/\lambda$, so
$$
 tH_i=\frac{i+1}{n+2i}H_{i+1}
       +\frac{n+i-3}{n+2i-4}H_{i-1},\qquad H_{-1}=0 .
$$
Collecting output coefficients gives (1), including row zero. In the orthonormal basis the off-diagonal entries squared are $(i+1)(i+n-2)/((2i+n-2)(2i+n))$. These give the claimed root limit by the two Rayleigh estimates. Interlacing puts the largest zero of $R$ above the largest zero of $H_{k-1}$, where $K_{k-1}$ is already strictly positive and stays positive. The zeros of the linear combination are simple by the same sign alternation. Therefore $R'(s)>0$, and $p$ is the kernel at $s$ through degree $k-1$ times $a_1 h_{k-1}/H_{k-1}(s)>0$. In particular $[F]_0=u a_1 h_{k-1}$. Matching the two highest coefficients gives $a_1=(n+2k-2)/k$ and
$$
 a_2=(u+s a_1)(n+2k-4)/(k-1).
$$
These limits and the repeated characteristic root give (2).

The formula for $h_l b_l$ in (4) has the correct normalization. Substitution of $(0,j,j)$ gives $(\lambda+j)(2\lambda)_j/(\lambda j!)=h_j$. Equating the recurrences in the first two indices determines the next row uniquely since $(i+1)/(n+2i)>0$. In the odd-parity recurrence, after clearing denominators the cross difference splits into the following two differences, in the notation of the final section of the proof.
$$
\begin{aligned}
 &(i+1)(a+1)(\lambda+b)(\lambda+c)(\lambda+j)
 -(j+1)(b+1)(\lambda+a)(\lambda+c)(\lambda+i),\\
 &(2\lambda+i-1)(\lambda+a)(b+1)(c+1)(\lambda+j)
 -(2\lambda+j-1)(\lambda+b)(a+1)(c+1)(\lambda+i).
\end{aligned}
$$
Writing $W=(a-b)(c+1)(\lambda+c)(\lambda-1)$, these factor as $W(\lambda+Q+1)$ and $-W(2\lambda+Q)$ respectively, which gives the required cancellation. Factoring at $a,b,c=-1$ as in the original proof is legitimate for $n\ge5$ and sets the forbidden terms to zero, including any degree $-1$. If $a,b$ or $c$ is below $-1$ all shifted terms vanish.

Writing $x_v=q-v$, the exact admissible ratio from (4) is
$$
 \frac{b_l(i,j-2)}{b_l(i,j)}
 =
 \frac{\lambda+j-2}{\lambda+j}
 \frac{\lambda+q}{2\lambda+q-1}
 \frac{x_i}{\lambda+x_i-1}
 \frac{\lambda+x_j}{x_j+1}
 \frac{x_l}{\lambda+x_l-1}.
$$
The middle pair involving $x_i,x_j$ cancels in the limit. The logarithmic derivative of (5) is negative, since the two denominators in the positive contribution are strictly larger than their counterparts in the negative contribution. Thus $\max\eta<r^2$ on any compact interior interval. All admissible bounded index shifts have bounded positive ratios there, including simultaneous odd shifts in two indices. Indeed the rising-factorial and ordinary-factorial arguments are of order $n$, with equal numbers of linear factors in numerator and denominator after cancellation. Their normalized rational expressions also have uniformly bounded derivatives of each fixed order. The parity condition is essential.

## Interior and truncation checks

In (7), the row sum of the conjugate is $v=M1$, with the off-diagonal entries serving as $w_h$. At a fixed initial $l$ all indices visited lie within distance $4md$ of $l$, so the conjugation and all derivatives only need a slightly larger compact interval. The expansion by induction gives $2b+c\ge a$ for each error after $a$ steps. For $a=2m$ and $|v|>B\sqrt\varepsilon$ the relative contribution for $c<2m$ is bounded by $O(B^{c-2m}\varepsilon^{b+c/2-m})$, and for $c\ge2m$ by $O(\varepsilon^b)$. This justifies choosing $B$ first, independently of $v,n$. The small-$v$ and wrong-parity cases then give (6) without any assumption of a simple zero of $v$.

Only the logarithmically many coefficients at the top of $p$ require a growth bound. In the recurrence matrices this range changes scaled indices by $O((\log n)/n)$, so conjugation by one fixed rescaled Jordan basis works for the entire range. For $L=\lceil A\log n\rceil$, the exact residual is
$$
 R-(t-s)p_*=
 \frac{k-L}{n+2(k-L)-2}a_{L+1}H_{k-L}
 -\frac{n+k-L-3}{n+2(k-L)-4}a_L H_{k-L-1}.
$$
Apply the matrix estimate through $L+1$. The ratio estimate at each fixed offset can start at $H_{k-1}$ or $H_{k-2}$ paired with the same factor of $R$, changing both the offset and the initial degree if needed to respect parity. Both starting terms are available with weights bounded away from zero in $F$. This gives the absolute residual bound $O((\rho\sqrt\theta)^L)[F]_l$ after multiplying by $(t+s)R P(t^2)$. Taking $A>m/\log(1/(\rho\sqrt\theta))$ suffices. The identity using $y(s^2)[F-F_*]_l$ keeps the rest of the tail nonnegative. It does not impose (6) on products near the boundary of the triangle inequalities.

## End regions and final step

For $l=o(n)$ the two small factorial indices have fixed shifts with opposite signs. Their rising-factorial ratio tends to one and their ordinary factorials give exactly the central-binomial ratio in (9). The large-index factors account for $r^{a+b}$ after the odd normalization. This also handles bounded $l$, with inadmissible terms zero. The $a_1$ term gives the common limit lower bound $1/\beta$ on both parities. The row action on a single $H_{k-a}$ sends the weight $r^a$ to $(\beta/r)r^{a+1}+\beta r\,r^{a-1}=\sigma r^a$ in the limit. This gives the upper bound $8\sigma^{j+1}$ for $t^j C$ and then the stated divided-difference estimate. The error sum is $16md\,\sigma^{2d-1}(1+\sigma^{2d})^{2m-1}$, which tends to zero as $d\to\infty$ at fixed $m$. In particular the constant coefficient has a strict positive margin of order $h_k$.

At the other end, the parity-compatible ratio after raising $l$ by two contains $x_l/(\lambda+x_l-1)=o(1)$ and the other factors are bounded. This argument also covers a numerator just above the degree, where it is zero. Every parity occurs in $R^2$ up to its degree. Multiplication by $t+s$ preserves the ratio estimate by positive termwise comparison, since $s\to\sigma>0$. The lowest input index contributing to the highest power $t^{2h} C$ is $l-2h$. It lies within the support even at the last output degree. Every lower power uses only inputs shifted upward by at least two, so their total is negligible. This handles the range above the degree of $F$, where adding a multiple of $F$ would be ineffective.

Both end estimates hold on fixed neighborhoods by contradiction along joint sequences $k/n\to\gamma$. Together with one compact interior estimate they allow a single $D=D_{\gamma,m}$. Finally $J=(y(t^2)+Dn^{-m})(t-s)p^2$ has the required sign and its constant coefficient is comparable to $h_k$, while $J(1)\asymp n^{-m}h_k^2$. The upper comparison for the constant coefficient follows by expanding (3) at $l=0$. Since $h_k\asymp K_{k-1}(1)$, the Delsarte quotient gives the asserted bound. For packing, eventually $s_0<1/2$ when $\sigma<1/2$. Radial projection from almost every point of the radius $\sqrt{2/(1-s_0)}$ observation ball gives the same-dimensional code constraint for centers at distance at least two. Integrating counts and taking the large-ball limit gives exactly the stated density factor.

## Reproducible checks

Run the following command at the workspace root. The [checker](check.py) uses symbolic algebra for the recurrence and rational ratios, exact spherical moments for 880 triple products, and rational enclosures for the constants in the growing-degree argument. The limiting arguments above are analytic.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 19 venv/bin/python sprint/a23/check.py
~~~
