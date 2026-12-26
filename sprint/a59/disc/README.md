# Audit of the disk polynomial and signed quadrature

I checked [a55's disk theorem](../../a55/wide/disc/README.md) through fde746e. I found no gap in the new argument. The extra frequency interval and $\gamma=.00231$ give the claimed $8.867\cdot10^{-9}$ gain over $\tfrac12\log_2(2\pi/e)$ for every integer dimension $n\ge4\cdot10^9$. This also proves the earlier $5.963\cdot10^{-9}$ claim at c1af193. I used the [packet and higher-dimensional results](../window/README.md), [dual envelope](../../a55/wide/envelope.md), and [underlying local proof](../notch/README.md) as inputs.

[All three source scripts passed](source.log). Independent directed checks on $2\cdot10^9\le m=n/2\le2.25\cdot10^9$ give the following bounds in reconstruction units.

| Contribution | Strict upper bound |
|---|---:|
| Full absolute pole cost | .039745 |
| Tails and remaining boundaries for the mass estimate | .150151 |
| High primal energies on the central axis | .001180 |
| First reweighted mass, before quadrature error | .752327 |
| Second reweighted mass, before quadrature error | .016714 |
| Combined quadrature error | .000006535 |
| Total | .96013 |

The first three lines are in [edges.log](edges.log), the two signed comparisons in [central.log](central.log). This calculation uses a different mesh, quadrature order, series, and interpolation in both parameters.

## Window and contour changes

The mass bound and the pointwise Cauchy bound come from separate applications of the contour identity. In the first one the full imaginary axis is the left edge and the right edge gives the same positive kernel as before. In the second one the pole at $u_0$ is strictly inside the displaced contour. The translated segment has distance at least $(1.45-\rho)\rho>1.44\rho$ from the pole, the connectors and rays have absolute height at least $.995L\rho>1.44\rho$, and the right edge has distance at least $.25$. The new square-root cuts start at absolute height $L\rho$ on the line $\Re w=-\epsilon\rho$. They are outside both contours. The moved saddle lines remain to their right. Zeros of the polynomial off the real interval cause no singularity since the window only multiplies the holomorphic integrand. Every division by a window value in the saddle and pole comparisons is at a real point.

For the larger $k$, the bounds $-k/2\le V'\le0$ and $0\le V''\le k/L$ on the positive real axis suffice. In particular $1-\lambda-k/2-.4-50b>0$. This gives the required sign of $F'(-.4b)$ and the earlier argument gives $F'(-1.01b)<0$. On $s\ge.5$, the smaller derivative bound $kL^2b/2$ for $|V'|$ gives $|h'|\le1.02b$. The vertical correction still has favorable sign. Minimizing $.49s^2+bs$ contributes $-b^2/1.96$ and $V(\epsilon)\ge-k\epsilon/2$, so $F_0\ge-f_0\rho^3$ with the new $k$. The inequality $k<1-\lambda-\gamma$ in the earlier absolute estimate is unnecessary here because the source retains $(k-1+\lambda+\gamma)j$ in full. Both normalized upper bounds are positive before converting the divisor $\rho e^{-M f_0}$ to $\rho e^{mF_0}$.

There is also a simple direct positivity proof for the polynomial. For $0\le d\le1$,
$$
 P_*(d)-\tfrac12=(1-d)\bigl(\tfrac12+d(2.349-1.029d)+d^3(3.033-1.604d)\bigr)\ge0 .
$$
For $d\le.18$ comparison of the linear coefficient to all remaining terms gives $P_*\ge1$. Thus on the real saddle segment $W(s)\ge.05b$, and through $s=.001$ the polynomial factor does not increase $E(s)$. The factor $1.001$ in the pole argument persists. For the window comparisons at large $x=\Re z$ use $|S-z|=L^2/|S+z|\le L^2/(2x)$. Hence $|1-d|\le L(1+L/(2x))/x$. The disk bound on $P_*'$ controls the ratio at all heights when $x\ge.5/\rho$. At small heights, $|d'|\le L/x^2$ and $|\Im z|\le.58$ improve this ratio to $1+96L\cdot.58/x^2$ for $x\ge8$.

For an independent derivative calculation with $r=.5$, set
$$
 G(d)=\frac{1-d^2}{1+d^2/3},\qquad S=L\frac{1+d^2}{1-d^2},\qquad d'=\frac{(1-d^2)^2}{2L(1+d^2)}.
$$
The window excluding its Gaussian equals $P_*(d)G(d)^2$. Differentiating this product directly gives the bounds in [kernel.py](kernel.py). On $[0,.58]\times[0,.58]$ and $[.58,8]\times[0,.58]$ in $z$ the upper bounds on $\rho|W'(s+iy)|/W(s)$ are $1.057606$ and $1.021765$, respectively. The two grids use $128\times128$ and $380\times48$ cells. The outer estimates and the four kernel and pole comparisons pass as well. See [kernel.log](kernel.log). This yields the floors $.392,.07$, joint factor $2.58$, and separate pole factor $1.001/1.44$. The original residue and non-atomic limiting arguments apply unchanged.

## Absolute comparisons

On the right and banks the enlarged window after removing its Gaussian is bounded by $17(1+r)^2L^2b/.46^2<.01$. The normalized operator estimate of $60$ and the removed diagonal of at most one cover all eight arc and bank costs with coefficient $61$ per piece. The decay rates with the new $\lambda$ and $f_0$ pay the two separate allowances of $5\cdot10^{-7}\sqrt{m_0/m}$. On the imaginary axis put $A=\Re Z(1-i\rho y)$, so $pA=\tanh(T\rho y)/(T\rho y)$. For the high-energy submeasure, the normalized real transform at $1/(p(1+36b))$ is at most one. At $A$ the gap estimate thus costs at most $e^{-mI((1+36b)pA)}$. The bound $I(1+g)\ge g^2/(2(1+g))$ follows by integrating $x/(1+x)$, and the lower bound on $pA$ gives $g>0$ throughout the central interval. This verifies the extra high-energy penalty without assuming any lower bound on the mass of the remaining terms.

[edges.py](edges.py) uses 16,384 cells per interval. On the displaced portion it evaluates $V(\epsilon-\zeta)$ without reflection. It uses the combined degree-13 series described below for $D-pZ$ and the quadratic series with full cubic error for $pZ-1$. For $w=-\rho\zeta$ set $B=(pZ(1+\rho\zeta)-1)/\rho$. The extra positive-part allowance is
$$
 \frac{d_+^2}{2(1-d_+)\rho^3},\qquad d_+=(\gamma b-(1-\gamma b)\rho\Re B)_+.
$$
The uniform upper bound for the normalized exponent is negative on every cell. On the original axis the high-energy estimate retains the Gaussian modulus. To integrate the outer rays we substitute $s=1/y$, $q=\epsilon s+i$, $S_*=i\sqrt{-q^2-L^2s^2}$. This is $sS(\epsilon+iy)$ since for $s>0$ the displayed value has positive real and imaginary parts, and the right limit at zero is $i$. The Jacobian cancels the factor $s^2$ in the modulus squared of the window ratio. This gives a regular expression through $s=0$. The tail exponent at $m_0$ is greater than one in magnitude, enough to dominate the $\sqrt m$ factor. The high central cost uses the larger factor $\sqrt{m_1}$.

## Two positive measures

With $q=p(1+\alpha b)$, $M=m\rho^3$, $J=M\alpha$ and $d\sigma=T^m e^{-mTq}d\mu$, substitution gives the signed exponent $MA+JB$ with $B=(1-pZ(1-w))/\rho$ as in the source. Pairing the upward imaginary axis by conjugation gives the real part divided by $\pi$. The ratio of the two measures is
$$
 \frac{d\sigma_t}{d\sigma}
 =(1-tb)^m e^{mTqtb}
 =e^{M d_t+J\rho t}.
$$
Hence $d\sigma_t$ has total mass $R(T(1-tb))\le1$. For $J<235$ use $t=0$, and otherwise use $t=22$. Each restricted measure has mass at most one even when the frequency split varies with dimension. The two positive upper bounds on the per-unit signed contributions can therefore be added. In taking the larger factor $\sqrt{m_1b}$ one first bounds the signed integral by a positive constant. The range $-\gamma M_1>-.0281$ through $36M_1<437$ is fully covered by the eight rectangles, with no gap at either division. This includes the new negative-frequency interval of fde746e.

## Quadrature and analytic continuation

The source has 86 cells, with 27 and 47 in the outer ranges and 12 near $L$. The outer cell lengths are $1.561/27$ and $2.811/47$, both below $.06$ and below the distance $.064$ from the closest outer endpoint to $L$. The ten dyadic cells each have length equal to the nearest vertical distance to $L$. The innermost two have length $\epsilon$ and distance at least $\epsilon$ from the upper branch point because of the real shift. Thus for each cell of half-length $a$ the actual distance of every point to $iL$ in the $z$ plane is at least $2a$. This verifies the sharp bounds directly even where the source tests include a tolerance.

In the radius-$a$ disk about each such point, the distances to the two branch points are at least $a$ and $L-a$. A holomorphic square root agreeing at the center exists on a neighborhood of the disk. Since $|S'|=|z/S|$, its change is bounded by $4.54\sqrt{a/(L-a)}<.63$. The center has $\Re S\ge0$, so $|L+S|>L-.63$ and $|r+S/L|>.11$ on the continued branch. The logarithmic derivative $u'/u=-1/S$ gives $|u|\le1.15$. These facts give the stated bounds on $W$ and $V'$. No globally consistent continuation through an entire cut is needed.

At real $y$ use $\Re D(1-w)=\log\Re Z(1-w)$ and $\log x+1-x\le0$ to obtain $\Re A\le f_0$. Also $0\le\Re B\le\chi\rho Y^2$. For the higher frequencies the measure change adds at most $-M_1d_{22}-235\rho\cdot22<0$. The fourth derivative bound on $D-pZ$ gives the quadratic derivative estimate at $1-w$. Including the other derivatives then gives $|A'|\le25$, $|B'|\le1.02$ throughout the disks, so the real exponent stays below $36$.

For degree parameter $n_*$, the squared norm of the monic node polynomial on $[-1,1]$ is $2\eta$, with $\eta=4^{n_*}/((2n_*+1)\binom{2n_*}{n_*}^2)$. The Hermite remainder for the real part has the square of this monic polynomial as factor on the scaled interval. The Cauchy derivative bound cancels the half-length to the power $2n_*$. Thus summing the errors costs at most $NY\eta\cdot2\cdot10^6 e^{36}$. The directed bounds are $.000052266$ for 48 nodes in the source and $.000003268$ for 50 in the independent check. The error is charged once to each of the two measures.

## Independent signed calculation

[central.py](central.py) uses 50 nodes on 91 cells, with 29 and 50 subdivisions in the outer ranges and the same dyadic central partition. The mesh checks use exact rational numbers. The Legendre root routine supplies initial approximations. The three-term recurrence independently checks opposite signs on 50 disjoint intervals about them, then computes each weight as $2(1-x^2)/(50P_{49}(x))^2$.

For $v=-i\rho y$ write $\pi v/\sin(\pi v)=\sum a_jv^{2j}$ and $\tan(Tv)/(Tv)=\sum b_jv^{2j}$. The degree-$i$ coefficient of $D(1+v)-pZ(1+v)+1+\log p$ is $a_{\lfloor i/2\rfloor}/i-b_{\lfloor i/2\rfloor}$ for $i\ge1$. For the combined series through degree 13 the omitted tail is bounded by
$$
 (11q/14+12p)\frac{(|v|/q)^{14}}{1-|v|/q},\qquad q=.8
$$
from $|D'|\le11$ and $|Z|\le12$ on that circle. The separate frequency factor uses the exact hyperbolic tangent. For the tilt, writing $a=\sqrt{1+\sinh^2(\pi\rho y)/H^2}/(\sinh(\pi\rho y)/H)$, each pole pair contributes $i d_B((a-B)^{-1}+(a+B)^{-1})$ inside the parentheses in the four-pair formula.

The source's sequential linear interpolation uses positive weights and the correct two second-derivative bounds. My independent implementation uses **quadratic interpolation** in each parameter at endpoints and midpoints. The one-variable error on a cell of width $h$ is at most $D_3 h^3/(72\sqrt3)$, since $\max_{0\le x\le1}|x(x-1/2)(x-1)|=1/(12\sqrt3)$. The quadratic basis has absolute sum at most $5/4$ on this interval, so sequential interpolation costs the first error plus $5/4$ times the second. The derivative bounds use the absolute weighted sum with $|A_t|^3$ or $|B_t|^3$ and the full exponent range. For interpolant values $a,b,c$ at $0,1/2,1$, the Bernstein coefficients are $a,2b-(a+c)/2,c$. Transforming first the rows and then the columns bounds each bivariate interpolant by its largest coefficient because the Bernstein basis is nonnegative and sums to one. The independent computation gives upper bounds $.752327$ and $.016714$ before quadrature error. Adding the two errors and all absolute costs gives the strict comparison at the top.

Finally $(1-\gamma b)(1+b)>1$ and $.81^m+.99<1$ retain the real-axis contradiction. The Stirling correction $\log(2\pi m)/(2m)$ decreases on the whole interval. At $m_1$ the linear term plus this correction, divided by $2\log 2$, exceeds $8.86765309\cdot10^{-9}$. From $n=4.5\cdot10^9$ onward use the already checked [primal split and subsequent estimates](../window/README.md).

## Replay

From the repository root with python-flint run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in check_kernel check_edges check
do
    taskset -c 7 venv/bin/python -B sprint/a55/wide/disc/$f.py || exit 1
done
for f in kernel edges central
do
    taskset -c 7 venv/bin/python -B sprint/a59/disc/$f.py || exit 1
done
~~~
