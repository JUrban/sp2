# Ratio 2.033 by radial Laplace design

**Theorem.** Let $n=2m$ be an integer with $m\ge10^{12}$. Use $|x|^2=(\pi/m)\|x\|^2$ and let $A_z(i,j)=e^{-mz|X_i-X_j|^2}$ for a finite set with mutual squared distances at least $.6366$. Suppose $\|A_t\|_{2\to2}\le M(1+t^{-m})$ for all real $t>0$, with $M\ge1$. For $z$ in the first quadrant put $\sigma=|z|$, $D=\Im z/\Re z$, $D_0=2.033$. Then
$$
 .99\le\sigma\le1.01,\qquad D\ge D_0+1.48(1-\sigma)_+
 \quad\Longrightarrow\quad
 [2(\sigma-\Im z)]^{m/2}\|A_z\|_{2\to2}\le60M . \tag{1}
$$
In particular this covers $D\ge D_0+1.53(1-\sigma)_+$. The proof uses the [two-sided shear](../../lead/spectral/packet.md). Its new input is a polynomial correction **inside the radial Laplace transform** of the probability law in the shear. This lets us enforce frequency bounds directly on the vertical lines appearing in the [stationary spectral obstruction](../../a42/obstruction.md). Varying the line with the distance range covers the cost of the finite caps.

## Probability density

Put $c=(D_0-1)/2$, $\ell_0=\sqrt{1+D_0^2}-D_0$ and $g_0=(1+\ell_0)/4$. Choose the rotation-invariant probability density $p(y)$ on Euclidean space having radius law $\rho(t)dt$ in $t=\pi\|y\|^2/(mc)$ from [the positive inverse Laplace construction](positivity.md). Write $\mathcal M(a)$ for the function called $M(a)$ there. Thus $\mathcal M(a)=\int_0^\infty \rho(t)e^{-mat}dt$. We use $d=1.999999$ and all 96 factors of [data.py](data.py) with the exact first-coefficient adjustment specified in that note.

For $p_c(y)=c^{-m}e^{-\pi\|y\|^2/c}$ the radius law is gamma of rate and shape $m$. Applying (3) of the positivity proof and integrating the gamma densities gives, for $\alpha=d-1$,
$$
 \int p_c^2/p
 \le1000\frac{\Gamma((1+\alpha)m)\Gamma((1-\alpha)m)}
                 {\Gamma(m)^2(1+\alpha)^{(1+\alpha)m}(1-\alpha)^{(1-\alpha)m}}
 \le10^6 .
$$
The second inequality uses Stirling's bound $(1-\alpha^2)^{-1/2}e^{1/(6m(1-\alpha))}<1000$ on the quotient. This does not require integrality of $m$ or $dm$.

## Exact Fourier estimates

Let $\psi(R)$ be the Fourier transform of $p$ at $v$ with $R=|v|^2$. For $\Re w>0$ Gaussian integration and polar coordinates give
$$
 \frac{m^m}{\Gamma(m)}\int_0^\infty R^{m-1}\psi(R)e^{-mwR}dR=w^{-m}\mathcal M(c/w).
$$
The right hand side is absolutely integrable on each vertical line by $|\mathcal M(c/w)|\le 1$. For $w=\beta+iy$ define
$$
 \mu(w)=\frac{\log|\mathcal M(c/w)|}{m}-\log|w|.
$$
For each row $(\beta,B,l,u)$ in [data.py](data.py) we have $\mu(\beta+iy)\le B$ for all real $y$. This is proved just below. Inverting the Laplace transform on that line gives
$$
 |\psi(R)|\le \frac{\Gamma(m)}{2\pi(mR)^{m-1}} e^{m\beta R}
 \int_{\mathbb R}|w^{-m}\mathcal M(c/w)|dy
 \le 40\sqrt m\exp\bigl[m(B+\beta R-1-\log R)\bigr]\quad(.15\le R\le6).
 \tag{2}
$$
Indeed $B>-\log 6$, and the integral outside $|y|\le6$ is at most $12\cdot 6^{-m}/(m-1)$ by power decay. Use $\Gamma(m)\le3m^{m-1/2}e^{-m}$.

For the vertical check put $\lambda=c/(2d)$, $W_j=\lambda/(a_j-1/2-i b_j)$. By direct factorization,
$$
 \mu(w)=(d-1-2d\sum_j\nu_j)\log|w|-d\log|w+2\lambda|
       +d\sum_j\nu_j\bigl(\log|w-W_j|+\log|w-\bar W_j|\bigr).
$$
The [directed computation](packet.py) covers $0\le y\le6$ by interval bisection. On an interval of length $s$, a term $t\log|w-W|$ has second derivative in modulus bounded by $|t|/q$ for $q$ the minimum squared distance to $W$. Therefore its chord gives an upper bound after adding $s^2 |t|/(8q)$. For a positive coefficient near a root one may instead use a constant upper bound in place of its chord, by maximizing the squared distance at the endpoints. This includes any zero on the interval. After summing, check the endpoints of the resulting affine upper bound. Conjugation and power decay cover the other $y$.

On $R\ge6$ use instead $w=(1+iy)/R$ in the inversion. Positivity gives
$$
 |\mathcal M(c/w)|\le \mathcal M(cR/(1+y^2))\le\mathcal M(6c/(1+y^2)).
$$
On $j/10\le |y|\le(j+1)/10$, $j=0,\ldots,39$, the script uses the upper endpoint in this last expression and the lower endpoint in $(1+y^2)^{-m/2}$. The product is at most $.28^m$. For $|y|\ge4$ use $|y|^{-m}$. The variable change cancels all powers of $R$ in the inversion, yielding
$$
 |\psi(R)|\le 40\sqrt m\cdot .28^m\qquad (R\ge 6). \tag{3}
$$

## Caps and the short sum

Use the finite cap proof of [a51](../../a51/README.md) with the parameters of [a55](../../a55/product.md#finite-caps), now at the 44 pairs $(x,e)$ of [caps.py](caps.py) and [capvals.py](capvals.py). Specifically take $q=.6366$, $N'=2m+1$, $\epsilon=10^{-9}$ and $u=1-.3183/x$ throughout. For the first nine rows take the classical sine trial with $w=30000$, $a=((1-u^2)^{-1/2}-1)/2+3\cdot10^{-8}$ and $t_0=a-1.6\cdot10^{-8}$. For the other 35 use the orthogonal-group trial with $w=10000$, the $a_i$ followed by the $b_i$ in each row and $\eta=1.001\cdot10^{-8}>(2w+10)/N'$. The checks verify all row gaps, the lower bound on $b_r$, the pairwise ratio gaps, the residue lower bounds with this error, the product sine test above $u+\epsilon$ and the entropy bound including $\epsilon$. All use the direct radius $x$ with scale factor one. The dimension prefactors remain covered by $10^{80}(N')^3< e^{m\epsilon}$ as in a55. This gives
$$
 N_p(y)\le4m e^{m(1+e)}y^m \quad(y\ge x)
$$
for the count within squared scaled radius $y$ of any center $p$. At the first radius $.3184$ the direct bound is $N_p(.3184)\le e^{.00001m}$.

For squared scaled radii through $.15$ the count is at most one by separation, and $|\psi|\le1$. On $[.15,.3184]$ use (2) with $\beta=4$ and the first direct count. The exponent after counting is below $-.001$ by convexity and the endpoint tests. On $[.3184,.45]$ use $\beta=1.5$, $B=-.716$ and sum separately on the cap intervals truncated at $.45$. The weight $e^{m(B+\beta R-1-\log R)}$ decreases there with logarithmic derivative of absolute value below $4m$. Partial summation costs at most $4m(1+4m)$ times the maximum exponential with exponent per $m$ given by $B+\beta R+e$, below $-.001$ by [packet.py](packet.py). Thus uniformly over translated centers the sum of $|\psi(R)|$ through $.45$ is at most $1+e^{-.0001m}$.

## Long intervals and residual transfer

For each remaining distance range $[l,u]$ from [data.py](data.py), subdivide further as in [transfer.py](transfer.py). Denote a subinterval by $[p,q]$ and choose a constant $h_0$, $C=h_0-g_0\in[0,1.2]$, $\kappa_0=h_0+g_0<2$. By (2) and convexity on this subinterval we have
$$
 |\psi(R)|\le40\sqrt m\, e^{mW}e^{-m C R},\qquad
 W=\max_{t\in\{p,q\}}\left(B+(\beta+C)t-1-\log t\right).
$$
The directed computation checks on each of 130 subintervals that
$$
 \begin{split}
 W+\log(\kappa_0/h_0)+.00001-p h_0^2/\kappa_0&<-10^{-6},\\
 W-\log h_0+e_j-I_-(\kappa_0 x_{j+1})&<-10^{-6},\\
 W-\log h_0+e_{\rm last}&<-10^{-6}.
 \end{split} \tag{4}
$$
Here $I_-(s)=s-1-\log s$ for $s<1$ and zero otherwise. The middle check covers all consecutive radii of the cap table. The choice of $h_0$ uses a floating-point heuristic. Every accepted bound is verified in Arb. The tail has (4) with $p=6$, $C=0$, $W=\log(.28)$ by (3) and the tail check.

By the [opposite residual calculation](../../a42/laguerre.md#the-middle-range-of-the-mixture), (4) gives uniformly in the center $p'$,
$$
 e^{mW}(\kappa_0/h_0)^m
 \sum_{|X_i-p'|^2\ge p(h_0/\kappa_0)^2}
       e^{-m\kappa_0|X_i-p'|^2}
 \le 600m^2 e^{-10^{-6}m}. \tag{5}
$$
Indeed the first check pays the direct count up to $.3184$. Each finite cap interval costs at most $4m(1+2m)$ times its exponential by partial summation, since $\kappa_0<2$ and all finite endpoints are below one. The last interval costs at most $4m(2m+2)$ times its exponential as in the [radial estimates](../../a42/laguerre.md#radial-estimates-and-scalar-verification).

Now use the identities in the [two-sided shear](../../lead/spectral/packet.md) with this $p(y)$. To distinguish the radius variable, write $R_D=\sqrt{1+D^2}$, $L=\sigma(R_D-D)$, and
$$
 \gamma=\frac{\sigma(D-\sigma)}2-c,\qquad
 \delta=\frac{2\sigma D-\sigma^2-1}4-c,\quad
 g=(1+L)/4,\quad h=C+\delta+g,\quad\kappa=h+g.
$$
Both $\gamma,\delta$ are nonnegative by monotonicity for $\sigma\ge1$ since $D_0>2.02$. For $\sigma=1-r<1$ one has
$2\gamma\ge(1.48\sigma+2-D_0-r)r$ and $2\delta\ge(1.48\sigma+1-D_0-r/2)r$.
Also $L<.236$ since $\ell_0<.233$. We claim $\kappa\ge\kappa_0$ and $\kappa/h\le\kappa_0/h_0$. Indeed
$$
 4(\kappa-\kappa_0)=2(\sigma R_D-R_{D_0})-\sigma^2+1.
$$
For $\sigma\ge1$ this is nonnegative. For smaller $\sigma$ use $R_{D_0}<2.267$, $R_D-R_{D_0}\ge .897(D-D_0)$ and $2\cdot.99\cdot .897\cdot1.48>2\cdot1.267+.01$. The ratio comparison follows from $C(g-g_0)\le g_0\delta$. This is automatic for $L\le\ell_0$ and otherwise $\sigma>1$ and
$$
 4C(g-g_0)\le1.2\cdot .233(\sigma-1)<(1+\ell_0)\delta
$$
using $2\delta\ge(D_0-1-.005)(\sigma-1)$. Thus (5) holds with the actual parameters by comparison at the same center, even for $C=0$.

For clarity, use the packet variables $v=A_z u$, $F,H$ as in the two-sided shear note. The mixed product is $(2/(\sigma R_D))^m\|v\|_4^4$ and the reciprocal integral gives
$\|F\|^2\le2\cdot10^6 M L^{-m}\|v\|_4^4$. For $\|H\|^2$ use units of $M^2\sigma^{-2m}L^{-m}\|u\|_4^4$. The short Schur estimate costs at most $(1+e^{-.0001m})\,2(1+L^m)<3$. For each long interval use the two-sided overlap formula with exponent $C+\delta$. The two remaining path directions have positive matrix bounded by $\operatorname{diag}(1,L)$ and determinant $Lh/\kappa$. The path estimate costs four and the opposite residual restriction costs two, so the total long contribution is at most
$$
 131\cdot40\sqrt m\cdot8\cdot600m^2 e^{-10^{-6}m}<1.
$$
All polynomial costs in these estimates are within $10^{12}m^5<e^{10^{-7}m}$. Consequently Cauchy–Schwarz gives
$$
 (2L/R_D)^{2m}\|v\|_4^4\le 8\cdot10^6 M^3\|u\|_4^4 .
$$
Since $L/R_D=\sigma-\Im z$ and $A_z^*=\overline{A_z}$, bounding the spectral radius of $A_z^*A_z$ by its induced $4\to4$ norm proves (1).

## Replay

From the repository root with Python, NumPy and python-flint, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for check in caps pos saddle packet transfer gain
do
    taskset -c 11 venv/bin/python -B sprint/a37/improve/$check.py
done
~~~

See also the [sharper packet slope](slope.md), [four-pair application](detour.md) and [full replay output](replay.log). The check scripts are independent of the optional [SciPy root search](optimize.py). That search puts candidate roots on the images of selected vertical lines under $w\mapsto 1/2+c/(4w)$, adds rectangular grids, and minimizes the worst excess by linear programming in the logarithmic weights. It samples the real-axis, angular, curvature and vertical-line constraints in the limit $d=2$. The directed checks allow the finite $d$ and rounding errors.
