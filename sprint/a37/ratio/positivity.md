# Radial law with a rational correction

Put $d=1.999999$, $N=dm$, $m\ge10^{12}$, $p=.4995$. Read the 218 decimal triples $(a_j,b_j,c_j)$ of [data.py](data.py) exactly, replacing the first $c_j$ by the solution of
$$
 \sum_j c_j\frac{1-2a_j}{(1/2-a_j)^2+b_j^2}=0.
$$
Write
$$
 Q_j(r)=\frac{(r-a_j)^2+b_j^2}{(1/2-a_j)^2+b_j^2},
 \qquad N_j=\lceil Nc_j\rceil,\qquad \nu_j=N_j/N.
$$
Use index $0$ for the unique real factor $(a_0,b_0)=(p,0)$, irrespective of its file position. We have $\alpha=-\nu_0>.000024$, all other negative weights have $a_j<p$, all other factors have $b_j>0$, and $.07<2\sum\nu_j<.09$. These checks and the coefficient calculation are in [model.py](model.py), with $\nu_j$ enclosed in $c_j+[0,5.02\cdot10^{-13}]$ throughout.

For $Z=1+a/d$ with $\Re Z>2p$, set
$$
 \mathcal M(a)=Z^{-N}\prod_j Q_j(Z/2)^{N_j}
$$
using the principal power. We prove that $\mathcal M(a)=\int_0^\infty \rho(t)e^{-mat}dt$ with
$$
 \int_0^\infty \rho(t)dt=1,\qquad
 \rho(t)\ge 10^{-6}\frac{N^N}{\Gamma(N)}t^{N-1}e^{-Nt}\quad(t>0). \tag{1}
$$
Indeed, the rational factor has a polynomial part of degree $2\sum N_j<.09N$ and partial fractions at $Z=2w$ with $\Re w\le p$. After multiplication by $Z^{-N}$ the polynomial terms are transforms of multiples of gamma densities of shape $N-k$ and rate $N$. The term $Z^{-N}(Z-2w)^{-k}$ is the transform of a convolution of the gamma density of shape $N$ and rate $N$ with $e^{2Nwt}$ times the gamma density of shape $k$ and rate $N$. This gives a continuous real density on $t>0$, possibly signed for now, with total mass $\mathcal M(0)=1$. On every such vertical line the density with the real exponential weight is integrable, as is its transform.

## Inversion on the vertical saddle

For $r>p$ define
$$
 J(r)=\sum_j \nu_j\log Q_j(r),\qquad x=(r-p)/r,\qquad
 P_j=\frac{r-p}{r-a_j-i b_j},
$$
$$
 \beta=x^2-2\sum_j\nu_j\Re(P_j^2),\qquad W=2x^3+4\sum_j|\nu_j||P_j|^3 .
$$
We will verify
$$
 NJ(r)+\log x\ge -10,\qquad .00004<\beta<2,\qquad
 2W<\min(105\beta,5000\beta^{3/2}).                         \tag{2}
$$
Given $t>0$ choose $r>p$ with $2rt=1-rJ'(r)$. The right side tends to $+\infty$ at $p$ and to $1-2\sum\nu_j$ at infinity. Invert at $Z=2r(1+i x\theta)$, obtaining
$$
 \rho(t)=Nx(2r)^{1-N}e^{Nt(2r-1)+NJ(r)}
            \int_{\mathbb R} U(\theta)\,\frac{d\theta}{2\pi},
$$
$$
 U(\theta)=e^{2iN(r-p)t\theta}(1+i x\theta)^{-N}
 \prod_j\left(\frac{Q_j(r+i(r-p)\theta)}{Q_j(r)}\right)^{N_j}.
$$
We will also verify for $\epsilon=5\cdot10^{-7}$ that
$$
 |U(\theta)|\le(1+\theta^2)^{-\epsilon N/2}.                 \tag{3}
$$

Near zero write $f=N^{-1}\log U$ with $f(0)=0$. Then $f'(0)=0$, $f''(0)=-\beta$. The third derivatives of the logarithms of the linear root factors have magnitudes $2|P_j/(1+i\theta P_j)|^3$ and the analogous expression with $\bar P_j$. For $j\ne0$, $|P_j|\le\sqrt{1+((a_j-p)/b_j)^2}<18$ by [saddle.py](saddle.py), while $P_0=1$. Thus for $|\theta|\le15000/\sqrt N$ the third derivative of $f$ has magnitude at most $2W$ since $(1-18\cdot15000/\sqrt N)^{-3}<2$.

Put $v=\sqrt{N\beta}\,\theta$. Throughout this central range (2) gives
$$
 |N f(\theta)+v^2/2|\le \frac{\min(105\cdot15000v^2,5000|v|^3)}{6\sqrt N}.
$$
The quadratic bound is below $.2v^2$ for $v\ne0$, and the cubic bound below $1$ for $|v|\le10$. Hence $|U|\le e^{-.3v^2}$ here, $\Re U>0$ on $|v|\le10$, and $\Re U>.6$ on $|v|\le1$. The integral of the central majorant on $|v|>10$ is below $.001$. Outside the central range put $z=\sqrt N\theta$, so $dv=\sqrt\beta\,dz$. For $15000\le |z|\le\sqrt N$ use $|U|\le e^{-\epsilon z^2/4}$ from (3). For $|z|\ge\sqrt N$ use $(2|z|/\sqrt N)^{-\epsilon N/2}$. The integrals in $dv$ are below $.001$ each, using respectively the bounds
$$
 \frac{\sqrt2\,e^{-\epsilon\cdot15000^2/4}}{\epsilon\cdot15000/4},
 \qquad
 \frac{2\sqrt{2N}\,2^{-\epsilon N/2}}{\epsilon N/2-1}.
$$
The latter decreases with $N$. Consequently the integral of $U$ in $d\theta/(2\pi)$ is real by conjugation symmetry and at least $.1/\sqrt N$.

Restore the prefactors and divide by the gamma density in (1). For $s=2rt$ this gives a lower bound
$$
 .1\sqrt N\,\Gamma(N)N^{-N}s^{1-N}e^{Ns-10}
 \ge .1\sqrt{2\pi}\,e^{-11}>10^{-6}
$$
by Stirling's bound and $s^{1-N}e^{Ns}\ge e^{N-1}$ by minimization. This proves (1).

## Real and local checks

All checks use directed Arb arithmetic. In [saddle.py](saddle.py), for $p<r\le p+.0001$ write $r=p+z$, and $J_*$ for $J$ omitting the real factor. On any subinterval with upper endpoint $h$ in $z$,
$$
 J+\frac{\log x}{N}\ \ge\ J_*+
 \left(-2\alpha+\frac1{N_*}\right)\log\frac{h}{.5-p}
 +\frac1{N_*}\log\frac{.5-p}{p+h},\qquad N_*=d\,10^{12}.
$$
This follows by monotonicity since both logarithms are negative and $-2\alpha+1/N_*<0$. The right side is positive by interval subdivision. On $.4996\le r\le 10$ we have $\log x>-9$. The script uses direct positivity of $J$, a midpoint value with first derivative bound, or on $|r-.5|\le.00005$ the uniform bound $J''>.5$ there. In this last case $J(.5)=0$ and $|J'(.5)|<5000/N$ from the exact first-coefficient equation and rounding, so $NJ\ge-5000^2/N>-1$. On $r\ge10$ the script verifies $rJ'(r)>0$ in $1/r\in[0,.1]$. The curvature calculation verifies the remaining bounds of (2) in the variable $y=(r-p)/(1+r-p)\in[0,1]$ using $P_j=y/(y+(p-a_j-i b_j)(1-y))$ for $j\ne0$.

## Global angular check

For (3) write $u=x\theta$, $s=u^2/(1+u^2)$ and for $j\ne0$ define
$$
 p_j=\frac{p}{p-(a_j+i b_j)(1-x)},\qquad
 A_j(x)=2\Re(p_j^2),\quad B_j(x)=|p_j|^4,
$$
$$
 q_j(x,s)=1+s(A_j(x)-2)+s^2(1-A_j(x)+B_j(x)).
$$
The squared modulus of the $Q_j$ ratio in $U$ is $(1+u^2)^2 q_j(x,s)$. For the real factor $q_0=(1+s(x^{-2}-1))^2$. Since $(1+\theta^2)/(1+u^2)=1+s(x^{-2}-1)$, it suffices to prove
$$
 \sum_{j\ne0}\nu_j\log q_j(x,s)+\lambda\log(1-s)
             -\gamma\log(1+s(x^{-2}-1))\le0,
$$
$$
 \lambda=1-2\sum_j\nu_j-\epsilon>0,\qquad \gamma=2\alpha-\epsilon>0 .
$$
At a zero of a positive factor the desired bound holds directly. Negative factors cannot have a zero on the integration line.

The [angular checker](angular.py) subdivides $[0,1]^2$. On a rectangle about $x_0$ with horizontal radius $a$ and $s\in[l,h]$, let $t=(l+h)/2$ unless $l=0$, when $t=0$. For $j\ne0$ put
$$
 d_j=A_j(x_0)-2,\quad e_j=1-A_j(x_0)+B_j(x_0),\quad z_j=1+t(d_j+t e_j).
$$
Replace $z_j$ by $10^{-8}$ if not certified larger, only for $\nu_j>0$. With $w_j=\nu_j/z_j$ the sum of the tangent expressions for the first two terms at $x=x_0$ is
$$
 S+s(T+sU_2),\quad
 S=\lambda(\log(1-t)+t/(1-t))+\sum_{j\ne0}(\nu_j\log z_j+w_j-\nu_j),
$$
$$
 T=-\lambda/(1-t)+\sum_{j\ne0} w_j d_j,\qquad U_2=\sum_{j\ne0} w_j e_j .
$$
To allow for varying $x$, add to $T$ an upper bound for
$$
 a\left|(1-s)\sum_{j\ne0}w_j A_j'(x)+s\sum_{j\ne0} w_j B_j'(x)\right|
$$
by the mean value theorem. The script differentiates the rational expressions directly. The real pole term is bounded above by replacing $x$ with its right endpoint, giving a convex function of $s$.

For $\nu_j<0,\ j\ne0$ add Taylor errors for the tangent approximation. Put $D_j=\sup|(1-s)A_j'(x)+s B_j'(x)|$ over the rectangle, evaluated by intervals. For $l>0$,
$$
 |q_j-z_j|\le \Delta_j=
  \sup_{l\le s\le h}|d_j+(s+t)e_j|\frac{h-l}2+a h D_j .
$$
Require $\Delta_j<z_j$ and add $-\frac12\nu_j(\Delta_j/(z_j-\Delta_j))^2$ to $S$. To check the resulting upper bound, check the endpoints of $[l,h]$ with added error $\max(0,-U_2)(h-l)^2/4$ for the quadratic. For $l=0$, $S=0$ exactly. We have $|q_j-1|\le s\Delta_j$ for $\Delta_j=\sup|d_j+s e_j|+aD_j$. Require $h\Delta_j<1$ and add $-\frac12\nu_j(\Delta_j/(1-h\Delta_j))^2$ to $U_2$. Use the chord of the real pole term from $0$ to $h$, divide by $s$ and check the endpoints of the resulting affine function. Equality holds at $s=0$ before division. Recursive subdivision gives the required bounds in 7496 cells.
