# Strict density gaps from close-pair counts

At separation $\sqrt2$ let $m$ count sites in a ball of radius $L\ge1$ and let $E$ count **ordered** pairs of distinct sites in this ball at distance at most $3/2$. Suppose
$$
 E\le K m+O(L^{n-1}).
$$
Then
$$
 m\le 2^{-n/2} U\operatorname{vol}(B_L)+O(L^{n-1})
$$
with the following constants. Each coefficient of volume is strictly below the corresponding root lattice value. A uniform pair estimate yields a uniform conclusion.

| $n$ | $K$ | $U$ | Root lattice number density |
|---:|---:|---:|---:|
| 5 | $49/2$ | 2.828 | $1/2$ |
| 6 | 49 | 4.61 | $1/\sqrt3$ |
| 7 | 92 | 7.98 | $1/\sqrt2$ |

## Fourier bound

Scale positions down by $\sqrt2$ so that separation is one. Write $B$ for the scaled ball and $V$ for its volume. Use $\widehat f(\xi)=\int f(x)e^{-2\pi i x\cdot\xi}\,dx$. The rational test below gives a radial Schwartz function $f$ with
$$
 \widehat f\ge0,\quad \widehat f(0)>0,\quad
 f(x)\le0\ (|x|\ge\sqrt{9/8}),\qquad
 f(x)\le H\ (|x|\ge1),\qquad
 (f(0)+KH)/\widehat f(0)< U
$$
for some $H>0$. Thus $\sum_{p,q\in B} f(p-q)\le m(f(0)+KH)+O(L^{n-1})$. For the reverse bound use the measure $\mu=\sum_{p\in B}\delta_p-(m/V)\mathbf1_B dx$, summing over packing sites. Fourier inversion gives
$$
 0\le \int \widehat f(\xi)|\widehat\mu(\xi)|^2\,d\xi
 =\sum_{p,q\in B} f(p-q)-\frac{m^2}{V}\widehat f(0)+O(L^{n-1}).
$$
Indeed $m/V$ is bounded by separation. Replacing the integral over $B$ of $f(p-y)$ by its whole-space integral in the cross term costs in total at most a constant times $L^{n-1}\int(1+|u|)|f(u)|\,du$. For displacement $u$, only sites within $|u|$ of the inner boundary can contribute, and disjoint balls of radius $1/2$ bound their count by $O((1+|u|)L^{n-1})$. The same volume estimate gives the continuum term. If $m>UV$, division by $m/V$ gives the claim, and otherwise it holds directly.

## Coefficients and verification

Put $u=2\pi |x|^2$. The [checker](low.py) records the integer coefficients $c_k$ in
$$
 f(x)=e^{-u/2}P(u),\quad
 P(u)=\sum_{k=0}^{15} c_k L_k^{(n/2-1)}(u),\quad
 Q(u)=\sum_{k=0}^{15}(-1)^k c_k L_k^{(n/2-1)}(u).
$$
Then $\widehat f$ uses $Q$ in place of $P$. Indeed the generating function for the individual terms $e^{-u/2}L_k^{(n/2-1)}(u)$ is
$$
 (1-t)^{-n/2}\exp\left(-\pi |x|^2\frac{1+t}{1-t}\right),
$$
by expanding in $t$. Its Gaussian Fourier transform replaces $t$ by $-t$. Comparing derivatives at zero proves the assertion.

Take $q=3.14159<\pi$ and $\eta=0.043215>e^{-\pi}$. The checker uses Machin's arctangent identity and a positive Taylor sum to verify the inequalities. It checks $Q>0$ on $[0,\infty)$ and $-P>0$ on $[9q/4,\infty)$. For a polynomial $F$ of degree $d$ on $[a,\infty)$, form
$$
 (1-t)^d F\left(a+\frac{10t}{1-t}\right).
$$
Its Bernstein coefficients on $[0,1]$ are $10^j [z^j] F(a+z)/\binom dj$. Standard de Casteljau subdivision at the midpoint continues until all coefficients are positive on each subinterval. This certifies positivity by the nonnegative Bernstein basis. Finally $P(2q)>0$ and $P$ decreases on $[2q,9q/4]$ by a rational upper bound on the derivative from the Taylor expansion at $2q$. It suffices to check $(P(0)+K\eta P(2q))/Q(0)<U$, taking $H=\eta P(2q)$.

Run `venv/bin/python sprint/a48/low.py` from the repository root with assertions. See the [output](low.log). The verification uses only standard-library rational arithmetic.
