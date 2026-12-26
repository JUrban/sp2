# Independent replay of Li's dimension-five sign conditions

We use the exact certificate in [Li's paper and data](../a31/README.md) at commit 7c17998e895690854512d486e44a824a00c4ee59. This note explains the independent replay in [audit.py](audit.py). The program checks the statements (D), (P), (T) of Theorem 6.3 directly. No C++ output enters an inequality. We also check that the archived [endpoint](../../flags/external/5/endpoint.log) describes the same data and normalization.

## Exact polynomials and the diagonal

[core.py](core.py) generates the normalized Gegenbauer polynomials from the binomial series of $(1-2xt+t^2)^{-(n-2)/2}$ and uses dimension three for Legendre polynomials. On an interval $[a,b]$ take the power coefficients $p_j$ of $f(a+(b-a)x)$. The Bernstein coefficient at index $i$ and degree $N$ is
$$
 \sum_{j=0}^i p_j\binom ij/\binom Nj .
$$
This follows by homogenizing with $1=x+(1-x)$. For subdivision at the midpoint the left-child matrix has entries $2^{-i}\binom ij$ for $0\le j\le i$, by the binomial theorem or de Casteljau averaging. Reversing both indices gives the right child. Each axis is treated separately.

For every symmetric block $A_l$ and $B_{jl}$ we check that $\det(xI+A_l)$ and $\det(xI+B_{jl})$ have positive coefficients. A nonpositive eigenvalue would give a nonnegative real root. For $M_0$ we then use the Schur complement. [counts.py](counts.py) builds the diagonal directly using an antiderivative of $\pi^2(R^2-x^2)^2/2$ for the cap and an upper enclosure of $\pi^2$. Both adjoining formulas are checked on their closed segments. Rational Bernstein subdivision proves (D).

## Pair inequalities

[paircheck.py](paircheck.py) constructs Li's kernel and the symmetric three-point polynomial restricted to a repeated site, as in [a31's pair proof](../a31/PAIRS.md). For [the full test](li_pairs.py) the ten unordered pairs of radial segments cover all stars. The cosine coordinate is split at zero and bounded above by its largest possible value from the law of cosines. The additional payment tests use smaller boxes.

Write $R=1.3$, $h=d/2$, $k=e/2$, $s=\sqrt{1-u^2}$ and $y=(k-hu)/s$. For $u\le0$ the two cap constraints already require squared norm at least two by Cauchy–Schwarz against the sum of the directions. For $u\ge0$ all boxes have $u<1/R$, so $h-ku,k-hu>0$ and the wedge split applies. Put $b^2=R^2-h^2$, $w=\sqrt{(b^2-y^2)_+}$. A vanishing $w$ gives zero overlap. Otherwise let $\gamma=\arctan(w/y)$ and $I_j=\int_0^\gamma(b\sin t)^j\,dt$. The code integrates the powers two and four using the elementary multiple-angle identities. Each wedge in Li's Lemma 3.2 contributes
$$
 \frac{4\pi}{15}\left(R^5\arctan\frac{hw}{Ry}
                 -h(R^4\gamma+R^2 I_2+I_4)\right).
$$
Indeed, in the angular integral first put $h\tan x=b\cos t$. With $z=b^2\sin^2 t$ the resulting integrand is $hz^3/(R^2-z)$. Divide $z^3$ by $R^2-z$ and integrate the remaining reciprocal by $\tan t$. Summing both orders gives the overlap. Its derivatives in $u,d$ are respectively $4\pi w^5/(15s)$ and $-2\pi I_4/3$, as in Li's Lemma 3.3. The latter follows from substituting $b\cos t$ in the boundary slice.

For the three gradient enclosures use [the monotonicities in a31](../a31/PAIRS.md#overlap-and-derivatives). With coordinate width $w_j$, midpoint $x_j^*$ and derivative range $[l_j,r_j]$, the overlap is bounded below by the midpoint overlap plus
$$
 \sum_j\left[\frac{l_j+r_j}{2}(x_j-x_j^*)-\frac{r_j-l_j}{4}w_j\right].
$$
This is the mean value theorem with a uniform error allowance. The test subtracts this lower bound, or a zero or monotone lower bound, from the polynomial plus the payment. When the opposite length must be at least $t$, one may also add
$$
 c\,(d^2+e^2-2deu-t^2),\qquad c\ge0,
$$
before checking all Bernstein coefficients are nonpositive. This is safe because the added term is nonnegative on the required domain. The code selects $c$ using tentative ratios, then verifies its sign and every coefficient including the correction. This step reduces the full (P) traversal to 3,118 leaves. Root conversion uses rational arithmetic. Subsequent arithmetic uses Arb enclosures at 176 bits, except for exact rational endpoints and pruning by the law of cosines.

## Triple polynomials

For ordered cosines $u\le v\le w$ let $G$ have these off-diagonal entries in positions $12,13,23$ and diagonal one. [triplepoly.py](triplepoly.py) builds the tail polynomial $\Phi_j$ from all shells numbered at least $j$. For a term $c_s x^s$ of the transverse normalized Gegenbauer polynomial of degree $l$ in dimension four, with $p=(l-s)/2$, its contribution to the projected polynomial is
$$
 c_s(w-uv)^s(1-u^2)^p(1-v^2)^p .
$$
Expand $(w-uv)^s$ first. For the monomial with $(-uv)^a w^{s-a}$, multiply both Legendre basis vectors by the corresponding factor $x^a(1-x^2)^p$ and contract them against the exact data block. Average over the three choices of the last coordinate. Symmetry of the first two is checked. Each variable has degree at most the initial degree $14,6,6$ of the tail.

The first traversal proves $\Phi_j\le0$ on $[-1,\bar u_j]^3$ intersected with the order and positive semidefinite constraints. Here $\bar u_j=1-2/s_j^2$ for shell endpoint $s_j$. We discard only boxes with inconsistent order or strictly negative upper Bernstein bound for
$$
 \det G=1+2uvw-u^2-v^2-w^2.
$$
The quadratic Bernstein coefficients of $x^2$ on $[a,b]$ are $a^2,ab,b^2$.

Triple root coefficients are exact rationals rounded upward to multiples of $2^{-52}$. Each scaled integer has absolute value less than $2^{62}$. For a degree $n$ axis with scaled entries smaller in absolute value than $2^{62-n}$, multiply by $2^n$ times the subdivision matrix, add $2^n-1$, and take the floor after division by $2^n$. The integer matrix is nonnegative with row sums $2^n$, so every partial sum fits signed 64-bit arithmetic. On larger input use successive midpoint averages with upward rounding. The largest intermediate sum plus one is then at most $2^{63}-1$. The upper bounds are preserved because the exact maps are convex combinations. The second traversal below uses the same arithmetic on a different root cube.

## Angular monotonicity of the triple volume

The second traversal handles the possible positive overlap. When $u\le2/R^2-1$ the first pair has null intersection. When $u+v+w\le (4+d_{\min})^2/(8R^2)-3/2$, with one norm at least $d_{\min}$ and the others at least two, the sum of the directions proves null intersection by Cauchy–Schwarz. The first traversal settles both regions. For the remaining region $0<u\le v\le w\le0.68$, the Gram matrix is positive definite. Indeed the determinant is concave in each separate variable, so its lower bound on $[0,0.68]^3$ follows from the eight positive corner values.

For fixed plane heights $h_i$, the common volume equals the integral over $x_i\ge h_i$ of
$$
 \frac{\pi}{\sqrt{\det G}}\,(R^2-x^TG^{-1}x)_+.
$$
The factor comes from the two-dimensional orthogonal disc and the Jacobian of projection coordinates. Put $H=G^{-1}$ and $r=R^2-x^THx$. Vary a symmetric off-diagonal entry $g_{ij}=g_{ji}$. Almost everywhere,
$$
 \partial_{g_{ij}}\frac{r_+}{\sqrt{\det G}}
 =\frac{2(Hx)_i(Hx)_j\,\mathbf1_{r>0}-H_{ij}r_+}{\sqrt{\det G}}
 =\frac{\partial_{x_i}\partial_{x_j}(r_+^2)}{4\sqrt{\det G}} .
$$
This follows by differentiating the inverse and determinant. Differentiation under the integral holds locally by bounded difference quotients on common compact support. The function $r_+^2$ is continuously differentiable with locally Lipschitz first derivatives. Integrating the mixed derivative over $x_i\ge h_i,x_j\ge h_j$ leaves $r_+^2$ at the two lower limits, which is nonnegative. Thus the volume increases weakly in each cosine. The **upper angular corner** alone suffices throughout an angular box, after restricting the corner to the order and shell limits. This monotonicity avoids interval inversion of a whole family of Gram matrices.

## Triple integral at a fixed corner

[triplevolume.py](triplevolume.py) uses Li's simplex substitution in (5.1). Put $\lambda=Hh$, $p^2=h^THh$, $\delta=R^2-p^2$. If some $\lambda_i\le0$, use the minimum of the three pair volumes as an upper bound. Otherwise $\delta\le0$ gives zero. For positive $\delta$ put $Q=\operatorname{diag}(\lambda)^{-1} H\operatorname{diag}(\lambda)^{-1}$ and $q=X^TQX$ for $X$ uniform on the three-coordinate simplex. The volume equals
$$
 \frac{\pi\delta^4}{192\sqrt{\det G}\prod_i\lambda_i}
 \,\mathbb E F(\delta q),\qquad
 F(c)=\frac{8z^3-3z^4}{5},\quad z=\frac{2}{1+\sqrt{1+c}} .
$$
For example this follows by writing $x-h=\delta t\,\operatorname{diag}(\lambda)^{-1}X/2$. Integrating the radial factor $t^2(1-t-\delta q t^2/4)_+$ from zero to $z$ gives $F(\delta q)/12$. The simplex area in the first two coordinates is $1/2$.

By Cauchy–Schwarz and convexity, $L=1/p^2\le q\le U=\max_i Q_{ii}$. We first try the chord of $F$ using $\mathbb E q=(\operatorname{tr}Q+\sum_{ij}Q_{ij})/12$. Then write $x=(q-L)/(U-L)$ and interpolate $F(\delta(L+(U-L)x))$ on $[0,1]$. Use a simple node at zero and double nodes at $1/4,3/4$, or double nodes at $1/6,1/2,5/6$. These Hermite polynomials are upper bounds. Indeed $F'=-3z^5/5$, $z'=-z^2/(4\sqrt{1+c})$, and induction by Leibniz's rule shows that all odd derivatives of $F$ are negative. The interpolation remainder has the sign of the corresponding odd derivative times $x$ times a product of squares. This sign follows by subtracting a multiple of that node polynomial to force one more zero at the evaluation point and applying Rolle's theorem repeatedly with multiplicities.

The code solves the interpolation systems with the exact inverse matrices applied to Arb values. For the moments it homogenizes $q-L$ as $X^T(Q-L\mathbf1\mathbf1^T)X$, expands its powers, and integrates with
$$
 \mathbb E X_1^a X_2^b X_3^c=\frac{2 a!b!c!}{(a+b+c+2)!}.
$$
A Jensen lower bound only skips a trial when the upper bounds cannot succeed.

## Covering the angular and radial domains

[li_triples.py](li_triples.py) starts each second traversal on $[1/8,7/8]^3$, which contains every possible positive-overlap angular triple. Order and shell limits decrease the upper corner and increase the lower corner used for the volume comparison. The polynomial bound still covers the entire box. For each of the three possible positions of the largest norm, the radial box has all norms in $[2,s_j]$ and one at least the previous shell endpoint, or two on shell zero. Volumes decrease weakly with these norms by set inclusion.

For a pair with lower cosine $c$ and opposite radial coordinate at most $d$, the other radius must be at least two. If $c>d/4$ this becomes
$$
 cd+\sqrt{4+(c^2-1)d^2}
$$
by the law of cosines and monotonicity. The checker rounds the square root down by exact integer arithmetic. It discards radial boxes only when even the upper radii violate the required angle. A radial upper bound is evaluated using the raised lower radii and the upper angular corner. Failure leads to more subdivision. Limits on radial work only return failure for that angular box, forcing a finer angular split. No unresolved box is accepted.

For a norm at least $2.5$ all triple blocks vanish and the intersection has zero volume by Li's Lemma 4.2, since $2.5^2>12-4/(R^2-1)=428/69$. This completes the coverage of (T).
