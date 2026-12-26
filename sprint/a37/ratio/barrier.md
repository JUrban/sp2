# Why the same cap estimates cannot give 2.030

This is a method-specific obstruction for the [rational packet proof](README.md), including the [2.031 refinement](secant/README.md). It allows arbitrary probability densities, arbitrary Fourier estimates and an independent residual parameter at every radius. Its key input is a **parabolic slit** extending the [straight-slit argument of a42](../../a42/obstruction.md). The obstruction depends on the particular estimates used after taking absolute values. It gives no lower bound for packing density.

## Assumptions and conclusion

Take $n=2m$ integral with $m\ge10^{12}$, $1<D\le D_*=2.03025$ and
$$
 c=(D-1)/2,\qquad g_D=(1+\sqrt{1+D^2}-D)/4,\qquad g=g_{D_*}.
$$
Use $|v|^2=(\pi/m)\|v\|^2$. For the 761 pairs $(x_j,e_j)$ in [caps.py](caps.py), put
$$
 E(k)=\max\{0,\ \max_j(e_j-I_-(k x_j))\},\qquad
 I_-(s)=\begin{cases}s-1-\log s&s<1,\\0&s\ge1.\end{cases}
$$
This is deliberately favorable to the packet proof. It uses $x_j$ in place of $x_{j+1}$ and drops the small-radius direct count. It is nondecreasing. Let $p$ be any probability density and let $p_c(y)=c^{-m}e^{-\pi\|y\|^2/c}$. Write $J=\int p_c^2/p$. Suppose that for $K\ge1$, $\delta\ge0$, with $R=|v|^2$,
$$
 |\widehat p(v)|\le
 \begin{cases}
 K\exp[-m(1+\log R)]& .3184\le R\le.45,\\
 K e^{m\delta}\displaystyle\sup_{h\ge g_D}
     \left(h\exp[-E(h+g_D)-(h-g_D)R]\right)^m &R>.45.
 \end{cases}                                                    \tag{1}
$$
The proof using (4) of the rational packet theorem implies (1) at $\sigma=1$ with $\delta=0$, $K=40\sqrt m$. Indeed (4) requires $W\le\log h-E(h+g_D)$ and the short sum uses $B+\beta R+e_j<0$.

**Claim.** For $\delta=0$ we have $JK>e^{.000028m}$. Even allowing $\delta=.00015$, if $D\le2.030$ we have $JK>e^{.000007m}$. Thus changing the spectral density alone or further subdividing the Fourier and residual intervals cannot reach $2.030$ under these estimates. The second version even allows the cap penalties to decrease by $.00015$ uniformly.

## Gaussian transform

Put $d=g_D-g\ge0$, $x=.6133$. For $\Re w>0$ define
$$
 P(w)=\left(\frac{w}{w+d}\right)^m
       \int p(y)e^{-\pi\|y\|^2/(w+d)}dy .
$$
It is analytic and bounded by one in modulus. By Cauchy–Schwarz against $p_c$ at the real point $x$,
$$
 JP(x)\ge \left(\frac{x}{x+d}\right)^m
       \left(1+\frac{c}{2(x+d)}\right)^{-2m}
 \ \ge\ \left(1+\frac{c+2d}{2x}\right)^{-2m}.                   \tag{2}
$$
Here $c+2d$ increases with $D$ because $D+\sqrt{1+D^2}-D$ does.

For $0\le t\le b=.0258$ write
$$
 B(t)=\sup_{h\ge g}[-\log(1+t/h)-E(h+g)] .
$$
This is above $-.08$ by $h=1$ and the scalar checks. On $\Re w=g+t$, Gaussian Fourier integration gives
$$
 |w^{-m}P(w)|
 =\left|\int \widehat p(v)e^{-\pi(w+d)\|v\|^2}dv\right|
 \le 10\sqrt m\,K e^{m(B(t)+\delta)} .                          \tag{3}
$$
Indeed, polar integration on squared scaled radii has measure $m^mR^{m-1}dR/\Gamma(m)\le\sqrt m\exp[m(1+\log R)]dR/R$. Up through $.3184$ use $|\widehat p|\le1$ and integrate $R^{m-1}$, using $1+\log(.3184)<-.09$. From $.3184$ through $.45$ use (1) and $g\cdot .3184>.09$. On $.45<R\le20$ the exponent per $m$, apart from $\delta$, is bounded for every $h\ge g_D$ by
$$
 1+\log(hR)-(h+t)R-E(h+g_D)
 \le -\log(1+t/h)-E(h+g)\le B(t).
$$
Beyond $20$, $hR\ge6$ gives $1+\log(hR)\le hR/2$ so that the exponent is at most $-.15R$. These bounds prove (3) including the prefactor.

## Parabolic slit

Take $a=.63776$, $r=g+b$, and $w(X)=r-bX^2+i a X$. Remove $w([-1,1])$ from the right half-plane. With the 36 coefficients $f_j$ from [green.py](green.py), define
$$
 F(s)=\sum_{j=0}^{35}f_j\cos(2js),\qquad
 U(z)=\frac1\pi\int_0^\pi F(s)
       \log\left|\frac{z+\overline{w(\cos s)}}{z-w(\cos s)}\right|ds .
$$
The function $U$ is harmonic off the slit, continuous up to the slit, vanishes on the imaginary axis and tends to zero at infinity. We verify
$$
 \log|w(X)|+U(w(X))+B(b(1-X^2))<.000014,                         \tag{4}
$$
$$
 U(x)-2\log\left(1+\frac{c+2d}{2x}\right)>
 \begin{cases}
 .000043 &D\le2.03025,\\
 .000172 &D\le2.030.
 \end{cases}                                                      \tag{5}
$$
Consequently the subharmonic function $m^{-1}\log|P|+U$ is bounded above throughout the slit domain by
$$
 .000014+\delta +m^{-1}\log(10\sqrt m K)
$$
by (3), (4) and the maximum principle. Evaluate at $x$ and use (2), (5) and $m^{-1}\log(10\sqrt m)<10^{-7}$ to obtain the claim.

## Directed check

For $z\notin[-1,1]$ solve $u+1/u=2z$ with $|u|<1$. Then
$$
 \frac1\pi\int_0^\pi F(s)\log|z-\cos s|\,ds
 =-f_0\log(2|u|)-\sum_{j=1}^{35}\frac{f_j}{2j}\Re u^{2j}.
$$
This follows by factoring $2u(z-\cos s)$ and using the log series. As in the straight-slit proof it extends continuously to $z=\cos\theta$ with $u=e^{i\theta}$ by the integrable logarithmic limit. Both quadratics in $Y=\cos s$ in the definition of $U$ have leading coefficient of modulus $b$. The checker sums the formula over the two numerator roots and subtracts it for the denominator roots, with the constants canceling. This also proves continuity near the slit. At $z=w(X)$ the denominator roots are $X$ and $i a/b-X$.

For a majorant of $B(t)$ divide $[g,2.5]$ into 8192 equal subintervals and append $[2.5,\infty)$. On a subinterval $[l,h]$ choose a lower bound $E_l$ for $E(l+g)$ using zero or a single cap. A floating-point calculation selects the cap and Arb evaluates it. By monotonicity,
$$
 B(t)\le\max_{[l,h]}-\log L_{l,h}(t),\qquad
 L_{l,h}(t)=e^{E_l}(1+t/h).
$$
Thus it suffices to bound $\log|w|+U(w)-\log L_{l,h}(t)$ for every interval. By symmetry take $X=\cos\theta$ with $0\le\theta\le\pi/2$, $t=b\sin^2\theta$. The script checks the bound $.000012$ at 2049 equally spaced nodes for every interval, comparing exponentials.

For interpolation put $T(q)=(a+2b)/q+((a+b)/q)^2$. The second derivative of $\log|w-z|$ in $\theta$ has magnitude at most $T(q)$ for $|w-z|\ge q$. For $U$ this covers the mirror term with $q=2g$. The denominator factors as $(X-Y)(i a-b(X+Y))$. The first factor gives a cosine polynomial by the log formula and the second has log modulus with second derivative bounded by $b/a+(b/a)^2$. Altogether the second derivative of each expression being checked has modulus at most
$$
 T(g)+\sum_j 2j|f_j|
  +\left(\sum_j|f_j|\right)\bigl(T(2g)+b/a+(b/a)^2\bigr)
  +2b/g+(b/g)^2 <25.
$$
This costs less than $.000002$ by linear interpolation. The real-point margins (5) are checked at the two upper endpoints. To replay from the repository root with NumPy and python-flint, run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 0 venv/bin/python -B sprint/a37/ratio/green.py
~~~
