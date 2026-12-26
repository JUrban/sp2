# A product correction for Laguerre packets

With the hypotheses and notation of [Astra 42's Laguerre packet](../a42/laguerre.md), take $n=2m$, $m\ge10^{14}$, $q\ge .6366$, $M\ge1$ and $z=a+ib$ on the first-quadrant unit circle. Then
$$
 |z-i|^m\|A_z\|_{2\to2}\le 10^4M\qquad(D=b/a\ge 2.070).
$$
Using only the classical spherical-code bound gives the same conclusion for $D\ge2.084$. The corresponding slit heights $2.17363$ and $2.18727$ are certified in [angular.py](angular.py). Applying [the low-threshold contour](../lead/exponent/low.md) gives, for every integer $n\ge2\cdot10^{14}$,
$$
 -\frac{\log_2\Delta_n}{n}\ge\frac12\log_2(2\pi/e)+1.62355\cdot10^{-6}.
$$
The added term increases to $1.64867\cdot10^{-6}$ from $n=2\cdot10^{16}$ onward. The classical-only packet yields $1.48754\cdot10^{-6}$ and $1.51460\cdot10^{-6}$ in the same ranges.

We replace the quartic correction in [Astra 42's coefficient method](../a42/quartic.md) by sixteen powers of positive quadratics selected using a linear program on the logarithms. We also move the Cauchy circle on the long part to a different center. The finite verification does not require the optimization.

## Product and real-axis constraints

Take $k=\lfloor .999999m\rfloor$, $\alpha=k/m$, $p_0=\alpha/(1+\alpha)$. For the exact rational triples $(a_j,b_j,c_j)$ of [model.py](model.py), with the first weight replaced there by the solution of a single linear equation, put
$$
 Q_j(r)=\frac{(r-a_j)^2+b_j^2}{(1/2-a_j)^2+b_j^2},\quad
 N_j=\lceil c_j m\rceil,\quad \nu_j=N_j/m,
 \qquad
 P(z)=\prod_j Q_j(z/(2p_0))^{N_j}.
$$
The equation sets $L'(1/2)=0$ for $L(r)=\sum_j c_j\log Q_j(r)$. We will use the following facts for all real $r\ge0$, with $J(r)=\sum_j\nu_j\log Q_j(r)$ and $u=1-\cos\theta$.
$$
 \begin{split}
 &L(r)\ge0,\qquad m J(r)\ge-14,\qquad
 0<\sum\nu_j<.25,\qquad -1<rJ'(r)<.95,\\
 &\sum_j\nu_j\log |Q_j(r e^{i\theta})|-J(r)
 \le (.99-rJ'(r))u. \tag{1}
 \end{split}
$$

The [directed checks](positive.py) use Arb at 128 bits. The inputs satisfy $0<a_j<1.6$, $0<b_j<1$, $a_j/b_j<15.5$. For $r\ge3$ each $Q_j(r)\ge1$. On $[.499,.501]$ one checks $L''>0$ using $L(1/2)=L'(1/2)=0$ to infer $L\ge0$. Other intervals in $[0,3]$ use direct positivity or the center value with a first derivative bound. Since $0\le N_j-c_jm<1$, the lower bound on $mJ$ follows from $\sum_j\log\min Q_j>-14$. The intervals for $\nu_j$ include the full rounding error.

For the angular inequality define $w=a_j^2+b_j^2$ and
$$
 K_j(r,u)=\frac{4r[a_j(r^2+w)+(u-2)wr]}{((r-a_j)^2+b_j^2)^2}.
$$
Then $|Q_j(r e^{i\theta})|^2/Q_j(r)^2=1+uK_j(r,u)$. The script uses rectangles in $t=r/(1+r)$ and $u$ on $[0,1]\times[0,2]$, clearing denominators in $t$. It bounds
$$
 r J'(r)+\sum_j \frac{\nu_j}2\frac{\log(1+uK_j(r,u))}u
$$
from above by replacing $K_j$ by its interval upper bound, then using the lower endpoint of $u$ in the quotient. This is valid since $\log(1+uK)/u$ is decreasing for fixed $K$ on its domain, with value $K$ at zero. At a zero of a factor the angular inequality holds by continuity in exponential form. It checks the bounds on $rJ'$ on the same rectangles. The replay uses 80 real intervals and 11079 rectangles.

## Coefficient positivity

For $Y\ge0$ we claim
$$
 [z^k]e^{zY}P(z)\ge10^{-10}Y^k/k!. \tag{2}
$$
The case $Y=0$ follows from $\deg P<k$. For $Y>0$ choose $r>0$ with $A=2p_0rY/m=\alpha-rJ'(r)$ by continuity, so $.049<A<2$. The normalized coefficient integral on radius $2p_0r$ has integrand
$$
 U(\theta)=e^{m(A(e^{i\theta}-1)-i\alpha\theta)}
 \prod_j\left(\frac{Q_j(re^{i\theta})}{Q_j(r)}\right)^{N_j}.
$$
By (1), $|U|\le e^{-.009 m(1-\cos\theta)}$. Near zero take $f=m^{-1}\log U$ with $f(0)=f'(0)=0$. To obtain the finite threshold use the [direct root estimate](../a51/quartic.md#positivity-estimate) as follows. For either root $v=a_j\pm i b_j$ we have $r/|r-v|\le\sqrt{1+(a_j/b_j)^2}<16$. Thus on the real interval $|\theta|\le100/\sqrt m\le10^{-5}$, putting $w=r e^{i\theta}$ and $d_j=1.001\sqrt{1+(a_j/b_j)^2}$ gives $|w/(w-v)|\le d_j$. The logarithmic derivative is $i p$, with $p=w/(w-v)$ satisfying $p'=ip(1-p)$. Consequently
$$
 |f''|\le 2+\sum_j 2\nu_j d_j(1+d_j)<10,\qquad
 |f'''|\le 2+\sum_j 2\nu_j d_j(1+d_j)(1+2d_j)<77
$$
by [positive.py](positive.py). Since $f''(0)$ is real, the phase at $\theta=t/\sqrt m$ for $|t|\le100$ is bounded in absolute value by $77|t|^3/(6\sqrt m)<1.29$. Thus the real part is positive there, exceeding $.65$ for $|t|\le.2$ by the second derivative bound and the much smaller phase there. On $100\le |t|\le\pi\sqrt m$ the absolute value is bounded by $e^{-.0018t^2}$ with integral below $.001$. The normalized integral in $d\theta/(2\pi)$ is real and at least $.001/\sqrt m$. Restore the factor $P(2p_0r)e^{2p_0rY}(2p_0r)^{-k}$, use $P(2p_0r)\ge e^{-14}$, and apply $Y^k/k!\le e^{2p_0rY}(2p_0r)^{-k}/\sqrt m$ by Stirling's bound. This proves (2).

## Fourier estimates

Keep the notation $D_0=2.070$ or $2.084$, $c=(D_0-1)/2$, $s=c/(1+\alpha)$, $p_s(y)=s^{-m}e^{-\pi\|y\|^2/s}$ and $H(\alpha)=(1+\alpha)\log(1+\alpha)-\alpha\log\alpha$. Write $L_0=\Gamma(m+k)/(\Gamma(m)\Gamma(k+1))\ge e^{mH(\alpha)}/(5\sqrt m)$. Use
$$
 p(y)=\frac{p_s(y)}{L_0}[z^k] e^{z\pi\|y\|^2/s}P(z).
$$
By (2) and the [Laguerre reciprocal estimate](../a42/laguerre.md#the-spectral-distribution),
$\int p_c^2/p\le10^{13}$. No normalization of $p$ is required.

Its Fourier transform $\psi(v)$ satisfies, with $R=\pi\|v\|^2/m$,
$$
 L_0\psi(v)=[z^k](1-z)^{-m}e^{-msR/(1-z)}P(z).
$$
This follows as in [the quartic argument](../a42/quartic.md#fourier-estimates). For a Cauchy contour around zero in $\Re z<1$ put
$$
 W=-H(\alpha)-\alpha\log |z|-\log|1-z|+\sum_j\nu_j\log|Q_j(z/(2p_0))|,
 \qquad C=s\Re(1/(1-z)).
$$
The integral estimate for $|\psi|$ is $5\sqrt m\int e^{m(W-CR)} |dz|/(2\pi|z|)$.

For $R\le.45$ take $z=p_0 e^{i\theta}$, $u=1-\cos\theta$ and $J_0=2\alpha(1+\alpha)$. We have
$$
 W+R(c-C)\le
 -\tfrac12\log(1+J_0u)+\frac12\sum_j\nu_j\log(1+uK_j(1/2,u))
 +\frac{.45c\alpha(1+2\alpha)u}{1+J_0u}\le-.1u.
$$
The [interval check](angular.py) divides through by $u$, applying the same monotonicity of the logarithmic quotient as above, now also at the upper endpoint for the negative term. Thus $|\psi|\le 10e^{-mcR}$, by $1-\cos\theta\ge2\theta^2/\pi^2$ on $[-\pi,\pi]$ and Gaussian integration.

For $R>.45$ use $z=-.21+.95 e^{i\theta}$. This circle encloses zero and lies in $\Re z<1$. The Jacobian $|dz|/|z|$ is at most $2\,d\theta$. At the reduced dimension threshold use [the finite cap and Stirling checks](../a51/README.md), which supply precisely the following cap estimates. Use the [cap table of the Laguerre proof](../a42/laguerre.md#radial-estimates-and-scalar-verification) with its two extra cap estimates for $D_0=2.070$, or the classical rows for $D_0=2.084$. Put $h=C+(1+\ell)/4$, $\kappa=h+(1+\ell)/4$ where $\ell=\sqrt{1+D_0^2}-D_0$. As in [the quartic transfer](../a42/quartic.md#transfer-to-the-packets) the required comparisons are
$$
 \begin{split}
 &W+\log(\kappa/h)+.013-.45 h^2/\kappa<-.0002,\\
 &W-\log h+\epsilon-I_-(\kappa Y)<-.0002,\\
 &W-\log h+\epsilon_{\rm last}<-.0002,
 \end{split}
$$
with $I_-(x)=x-1-\log x$ for $x<1$ and zero otherwise. The middle check applies for consecutive table entries with first error $\epsilon$ and next radius squared $Y$. The script verifies these inequalities by interval bisection on $0\le u\le2$, using $|z|^2=.74^2+2\cdot.95\cdot.21 u$, $|1-z|^2=.26^2+2\cdot.95\cdot1.21u$, and $|Q_j(x+iy)|^2$ by expanding real and imaginary parts. It also checks $C>0$, $\kappa<2$ and the short estimates using the new $c$, with margin $.003$ in the latter.

## Operator bound and replay

Use [Astra 42's packet identities](../a42/laguerre.md#packet-identities) with this $p$, $v=A_z u$, and $\delta=(D-D_0)/2\ge0$. They give the same mixed identity and
$$
 \|F\|^2\le 2\cdot10^{13}M\ell^{-m}\|v\|_4^4
$$
with $\ell=\sqrt{1+D^2}-D$ now at the actual ratio. On the short part the indicated radial estimates and cap partial summation bound the truncated row and column sums of $|\psi|$ by $10(1+e^{-.002m})$, yielding the same $30M^2\ell^{-m}\|u\|_4^4$ bound as in [the quartic transfer](../a42/quartic.md#transfer-to-the-packets). On the long part the three comparisons above imply its estimate (3) by the same partial summation and monotonicity with $C$ replaced by $C+\delta$ as $D$ increases. The extra factor two for the contour Jacobian still leaves the contribution below one unit since $10\sqrt m\cdot8e^{-.0001m}<1$. Thus
$$
 \|H\|^2\le31M^2\ell^{-m}\|u\|_4^4.
$$
Cauchy–Schwarz and the spectral radius argument give the stated constant since $31\cdot2\cdot10^{13}<10^{16}$ and $M\ge1$.

The [replay](product.log) includes the slit substitutions $x=(Y+e^{-\pi Y}/2)/(1-2Y e^{-\pi Y})$, $x-1/(4x)>D_0$ and $2(1-2e^{-2\pi Y})/\pi>.6366$ at the two heights. The ratio increases thereafter by the usual derivative numerator $1-(\pi/2+2\pi Y^2)e^{-\pi Y}+e^{-2\pi Y}>0$.

The low contour theorem applies since $q_0>.6366$ and subtracting the unit diagonal costs at most one, so the normalized bound $10^4+1$ fits within $m^2$. The [slope check](gain.py) uses the [harmonic bank](../a41/optimal.md) with $c=.31354298$ at $Y_0=2.17363$ and $.31368981$ at $Y_0=2.18727$. Its [directed output](gain.log) gives the displayed gains since $\eta$ of that contour decreases with dimension.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 11 venv/bin/python -B sprint/a37/positive.py
taskset -c 11 venv/bin/python -B sprint/a37/angular.py
taskset -c 11 venv/bin/python -B sprint/a37/gain.py
~~~
