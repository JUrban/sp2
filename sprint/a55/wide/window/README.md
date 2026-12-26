# Splitting the primal mass gives a gain from dimension $4.5\cdot10^9$

For unrestricted congruent ball packings in every integer dimension $n\ge4.5\cdot10^9$,
$$
 -\log_2(\Delta_n)/n\ge\tfrac12\log_2(2\pi/e)+8.867\cdot10^{-9}.
$$
For $n\ge5\cdot10^9$ use [the stronger bound](../laplace/signed.md). Take $m_0=2.25\cdot10^9\le m=n/2\le m_1=2.5\cdot10^9$ here. We give all changes from [the signed proof](../laplace/signed.md), [its variable contour](../laplace/contour.md), and [the underlying local construction](../notch.md).

Keep the [ratio 2.034 packet and slope](../laplace/README.md) with
$$
 L=1.537,\quad \lambda=.0159,\quad \gamma=.004,\quad
 t_0=.995L,\quad M=m\rho^3,\quad f_0=k\epsilon/2+\rho/(4\cdot.49).
$$
The [dual envelope](../envelope.md) and packet apply throughout. We retain the bounds for $F_0$ and the paid boundaries with one adjustment. In the estimate (7) of the local contour proof use $61$ in place of $m^2$ on the eight arcs and banks, from the operator constant $60$ and the diagonal bound 1. Thus their combined contribution in units $\rho e^{-M f_0}$ is at most
$$
 \frac{8\cdot61}{\rho} e^{-mb(.46\lambda-f_0\rho)}
 <5\cdot10^{-7}\sqrt{m_0/m}.
$$
The right edge other than the low energies contributes at most
$$
 \frac{5m^2}{\rho}e^{-mb(\lambda-(3.49+f_0)\rho)}
 <5\cdot10^{-7}\sqrt{m_0/m}
$$
by the same dual-excess argument. Both comparisons follow at $m_0$ and improve thereafter. The script [rays.py](rays.py) checks these and all earlier geometric requirements via the variable contour script with the option `parts="rays"`.

## Kernel constants

In (8) of the local construction take $.392$ for $s\le.001$ and $.08$ otherwise. To see the first bound observe
$$
 D'''(0)=2-\pi^2/3,\quad Z''(0)=2p-2T/3.
$$
Since $|D^{(4)}|\le6\cdot7/.4^3<657$, we have $|D'''|<2$ up to radius $.001$ about zero, and $|D'''|<3$ up to radius $.002$. Also $|Z''|<2$ up to radius $.001$ by $|Z'''|\le300$. For $s\le.001$ in the low kernel, $v\ge.999$ and $0\le x\le.001/p+2.04b<.002$. Thus $.49<a=F_x''(s)/(2v)<.503$. For the lower bound use $F_x''\ge 1-2\cdot.001-6b-2\cdot.002$. For the upper use $F_x''\le1+2\cdot.001+6b+\rho\chi L/2+38\cdot2.04b$ as before.

On the segment through $y_*=\min(.001,L\rho/2)$,
$$
 |F_x'''(s+iy)|\le3+300\cdot.002+24b+2\chi<6 .
$$
Hence Taylor gives drop at least $.48vy^2$ here. Retain the earlier $.3$ coefficient beyond this window up to height $.01$. The Gaussian comparison of [the variable proof](../laplace/contour.md#kernel-and-reconstruction) now has integrated error below $.031$ with pole error below $.007$ in this first case. Elsewhere the old calculation gives integrated error below $1.01$ and pole error below $.2$ at the new endpoint. These inequalities and the resulting kernel floors are verified by [kernel.py](kernel.py). The joint coefficient in the pole argument can now be taken to be $2.58$, since the three bounds are
$$
 \frac{1.001\cdot1.007\sqrt{1+1.01b}}{.392},\qquad
 \frac{.001\cdot1.70}{.08},\qquad
 \frac{1.001(\sqrt{\pi/.3}+1.01)}{.001\pi\sqrt m\cdot.08}.
$$

## Using a common measure on the displaced segment and the rays

Use the [signed proof's](../laplace/signed.md#connector-integral) positive measure $d\sigma(q)=T^m e^{-mTq}d\mu(q)$ of mass at most one. Call a primal term low when $-\gamma\le\alpha=(Tq-1)/b\le1.5$. Let $w_0\in[0,1]$ be the mass of these terms, so the remaining high terms have mass at most $1-w_0$. Write $R_{\rm lo}$ and $R_{\rm hi}$ for their respective contributions to $R$.

The absolute bound (4) of the local contour proof on the imaginary rays $w=\pm i\rho y$, $y\ge t_0$, is the integral of the following positive measure, using the same divisor $\rho e^{-M f_0}$ as before,
$$
 d\tau_m(y)=\frac{(1+r)^2 e^{-M(D_*-f_0)}}{\pi\,(r^2+(y^2/L^2-1)_+)}\,dy.
$$
Here $r=1/2$ and $D_*=C(1-(1-t_0^2/L^2)^{3/2})-k\epsilon/2$. Indeed before using $R\le1$ the integrand is bounded by the same weight times $R(A)$, with $p A=\tanh(T\rho y)/(T\rho y)$. This also holds separately for each group of terms using its own contribution to $R$.

Put $Y=2.5$. For $y\in[t_0,Y]$ we have $1-\chi b y^2\le p A\le1$. For each low term the ratio of its contribution to $R(A)$ to its $d\sigma$ mass is
$$
 \exp\big(m(-I(p A)+\alpha b(1-p A))\big)\ge
 \ell(y):=\exp\left[-m_1 b^2
 \left(\frac{\chi^2y^4}{2(1-\chi b y^2)}+\gamma\chi y^2\right)\right]
$$
by $I(1-u)\le u^2/(2(1-u))$ for $0\le u<1$. Therefore
$$
 R_{\rm hi}(A)\le1-R_{\rm lo}(A)\le1-w_0\ell(y).
$$
On this part of each ray we bound just the high terms absolutely and include the low terms in the signed integral below. Beyond $Y$ use the original absolute cost. The total ray cost outside the signed integral is thus at most
$$
 \int_{t_0}^\infty d\tau_m-w_0\int_{t_0}^Y\ell(y)\,d\tau_m(y). \tag{1}
$$
The ratio of the second integral without $w_0$ to the first is independent of $m$. The script bounds it below by the right endpoint rule against the exact integrated weight on $[t_0,L]$ and on 128 equal intervals covering $[L,Y]$, since $\ell$ decreases. Multiplication by $\sqrt m$ leaves this whole upper bound decreasing with $m$.

## Signed integrals and final comparison

Call the union of the displaced vertical and the two horizontal portions $.01\le j\le2L$ the inner portion. Retain the full absolute bound on the short remaining pieces $0\le j\le.01$. For a low primal energy the signed contribution of the inner portion and the two rays up to $Y$ is the following real expression in the notation $W_*,E$ of [the signed proof](../laplace/signed.md#connector-integral). Put $J(\zeta)=W_* e^{M E(\zeta,\alpha)}$. Then it is
$$
 \frac1\pi\left(
 \int_0^{t_0}\Re J(2L-iy)\,dy
 +\int_{.01}^{2L}\Im J(j-it_0)\,dj
 +\int_{t_0}^Y\Re J(-iy)\,dy
 \right).
$$
Use the signed proof's Taylor enclosure with $1.5$ in place of $.2$ in the error. All points have $|\zeta|<3.5$. On the rays the analytic expression is evaluated directly with $V(\epsilon-\zeta)$ using the principal branch, which gives the same formula by reflection. On the inner portion $\Re(pZ(1+\rho\zeta)-1)>0$ as in the signed proof. Hence the high terms on that portion are bounded by absolute integration of the first two integrands at $\alpha=1.5$. The high terms on the rays are already covered by (1).

The [directed calculation](rays.py) uses 1024 cells per integral for each fixed parameter rectangle. The mass estimate uses the new signed combination, and the pole contribution from all controlled boundaries still uses absolute values. In units of the final reconstruction bound the common fixed costs are less than $.018072$. These consist of $(1.01/L)B_{\rm all}$ and $2.58\sqrt{m_0 b}$ times the cost of the $j\le.01$ pieces and other controlled boundaries excluding the inner portion and the rays. The latter pieces use 64 cells as before. Adding (1) with factor $2.58\sqrt{mb}$ increases this common bound to
$$
 (1-w_0)\cdot.926060+w_0\cdot.472803
$$
as an upper estimate, using the endpoint $m_0$. The high absolute integrals with factor $2.58\sqrt{m_1 b}$ cost below $.051105$ per unit of mass. For the low signed expressions use the same factor and the rectangle $m_0\rho^3\le M\le m_1\rho^3$, $-\gamma\le\alpha\le1.5$. The adaptive check with 164 accepted rectangles gives upper bound $.511803$ per unit of mass. Consequently the reconstruction bound is strictly below
$$
 (1-w_0)(.926060+.051105)+w_0(.472803+.511803)<.99 .
$$
The contradiction, the finite Gaussian inequality and the density conclusion follow from the local proof. The linear increment $\gamma b/(2\log 2)$ exceeds $8.867\cdot10^{-9}$.

From the repository root with python-flint run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in kernel rays
do
  taskset -c 13 venv/bin/python -B sprint/a55/wide/window/$f.py || exit 1
done
~~~

See [kernel.log](kernel.log) and [rays.log](rays.log). The computations give directed arithmetic bounds for the proof.
