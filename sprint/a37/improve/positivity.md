# Positive inverse Laplace transform

Put $d=1.999999$, $N=dm$, $m\ge10^{12}$. Use the exact decimal triples $(a_j,b_j,c_j)$ from [data.py](data.py) and **replace the first coefficient** by solving
$$
 \sum_j c_j\frac{1-2a_j}{(1/2-a_j)^2+b_j^2}=0.
$$
Write
$$
 Q_j(r)=\frac{(r-a_j)^2+b_j^2}{(1/2-a_j)^2+b_j^2},
 \qquad N_j=\lceil Nc_j\rceil,\quad \nu_j=N_j/N,\quad
 J(r)=\sum_j\nu_j\log Q_j(r).
$$
The following estimates are proved below, uniformly in $r>0$ and real $u$.
$$
 \begin{split}
 &c_j>0,\quad 0<a_j<3,\quad b_j>0,\quad a_j/b_j<151,
 \quad 2\sum_j\nu_j<.99,\quad NJ(r)\ge-1,\\
 &\sum_j \nu_j\log |Q_j(r(1+iu))|-J(r)
 \le \frac{.99}2\log(1+u^2). \tag{1}
 \end{split}
$$
With $p_j=r/(r-a_j-i b_j)$ set
$$
 \beta=1-2\sum_j\nu_j\Re(p_j^2),\qquad V=2+4.16\sum_j\nu_j |p_j|^3 .
$$
We also have
$$
 .04<\beta<500,\qquad V<5000\min(\beta,\beta^{3/2}). \tag{2}
$$

## Transform and saddle

For $\Re a>-d$ put
$$
 M(a)=(1+a/d)^{-N}\prod_j Q_j\left((1+a/d)/2\right)^{N_j},
$$
using the principal power. Expansion in $1+a/d$ realizes $M$ as the Laplace transform $\int_0^\infty \rho(t)e^{-mat}dt$ of a real linear combination of gamma densities of rate $N$ and shapes $N-k$, with $k$ a nonnegative integer $<.99N$. Its total mass is one by $M(0)=1$. We will prove the pointwise lower bound
$$
 \rho(t)\ge .001\,\frac{N^N}{\Gamma(N)}t^{N-1}e^{-Nt}\quad(t>0). \tag{3}
$$

Choose $r>0$ with $2rt=1-rJ'(r)$. This is possible by continuity at the endpoints since $rJ'$ tends to zero at zero and to $2\sum\nu_j$ at infinity. Laplace inversion on $a=d(2r(1+iu)-1)$ gives
$$
 \rho(t)=N(2r)^{1-N}e^{Nt(2r-1)+NJ(r)}
            \int_{\mathbb R} U(u)\,\frac{du}{2\pi},
$$
$$
 U(u)=e^{2iNrtu}(1+iu)^{-N}
 \prod_j\left(\frac{Q_j(r(1+iu))}{Q_j(r)}\right)^{N_j}.
$$
Fourier inversion applies to the exponentially weighted gamma combination by integrability of both it and its transform. By (1),
$|U(u)|\le(1+u^2)^{-.005 N}$. Near zero take $f=N^{-1}\log U$ with $f(0)=0$. Then $f'(0)=0$ and $f''(0)=-\beta$. The logarithms of the linear root factors give third derivative magnitudes $2|p_j/(1+iup_j)|^3$ and the analogous expression with $\bar p_j$. On $|u|\le 100/\sqrt N$, $|p_j|\le\sqrt{1+(a_j/b_j)^2}<152$ gives $|f'''|\le V$ by $(1-152\cdot100/\sqrt N)^{-3}<1.04$.

Set $v=\sqrt{N\beta}\,u$ in this range. By (2) we have
$$
 |N f(u)+v^2/2|\le \frac{5000}{6\sqrt N}
                 \min(100 v^2, |v|^3).
$$
Hence $|U|\le e^{-.4v^2}$, $\Re U>0$ on $|v|\le10$, and $\Re U>.6$ on $|v|\le1$. The integral of the majorant on $|v|>10$ is below $.001$. Outside the range, write $x=\sqrt N\,u$, so $dv=\sqrt\beta\,dx$. For $100\le |x|\le\sqrt N$, (1) gives $|U|\le e^{-.0025 x^2}$ using $\log(1+s)\ge s/2$ on $[0,1]$. For $|x|\ge\sqrt N$ use $|U|\le (2|x|/\sqrt N)^{-.005 N}$. Both tail integrals in $dv$ are below $.001$ by [saddle.py](saddle.py), with the latter estimate decreasing in $N$. By conjugation symmetry the integral of $U$ in $du/(2\pi)$ is real and at least $.008/\sqrt N$.

Restore the prefactors and divide by the gamma density in (3). With $s=2rt$ this gives a lower bound
$$
 .008\sqrt N\,\Gamma(N)N^{-N}s^{1-N}e^{Ns-1}
 \ge .008\sqrt{2\pi}\,e^{-2}>.001,
$$
using Stirling's bound and $s^{1-N}e^{Ns}\ge e^{N-1}$ by minimization. This proves (3).

## Directed verification of (1) and (2)

The [interval checks](pos.py) use 100-bit Arb arithmetic, with independent enclosures $c_j+[0,5.02\cdot10^{-13}]$ for the rounded weights. Write $x=r/(1+r)$. The real-axis check covers $x\le .85$ by bisection. Each interval uses direct positivity or the value at its center with a first derivative bound and $dr/dx=(1-x)^{-2}$. On $.332\le x\le.334$ it may instead use $J''(r)>.5$ throughout this fixed interval. Indeed $J(1/2)=0$ and $|J'(1/2)|<430/N$ from the exact first-coefficient equation and rounding, so $NJ\ge-430^2/N>-1$. For $x\ge.85$ each $Q_j(r)\ge1$. The curvature calculation verifies (2) by interval bisection on $[0,1]$ in $x$ using $p_j=x/(x-(a_j+i b_j)(1-x))$.

For the angular inequality set $s=u^2/(1+u^2)$ and define
$$
 A_j(x)=2\Re(p_j^2),\quad B_j(x)=|p_j|^4,\qquad
 q_j(x,s)=1+s(A_j(x)-2)+s^2(1-A_j(x)+B_j(x)).
$$
The ratio $|Q_j(r(1+iu))/Q_j(r)|^2$ equals $(1+u^2)^2 q_j(x,s)$. Thus it suffices to show
$$
 \sum_j \nu_j\log q_j(x,s) + \lambda\log(1-s)\le0,
 \qquad \lambda=.99-2\sum_j\nu_j>0 .
$$
At a zero use the inequality in exponential form. On a rectangle about $x_0$ with horizontal radius $a$ and $s\in[l,h]$, choose $s_0=(l+h)/2$ unless $l=0$, in which case $s_0=0$. Let $z_j=q_j(x_0,s_0)$ if certified above $10^{-6}$ and $z_j=10^{-6}$ otherwise. Use the affine tangent upper bounds for the logarithms at $z_j$ and $1-s_0$. With $w_j=\nu_j/z_j$ the resulting bound at $x_0$ is
$$
 S+s(T+sU),\quad
 S=\lambda(\log(1-s_0)+s_0/(1-s_0))
       +\sum_j(\nu_j\log z_j+w_j-\nu_j),
$$
$$
 T=-\lambda/(1-s_0)+\sum_j w_j(A_j(x_0)-2),\qquad
 U=\sum_j w_j(1-A_j(x_0)+B_j(x_0)).
$$
In particular $U\ge0$ termwise. To allow for $x$ varying add to $T$ an upper bound for
$$
 a\left|(1-s)\sum_jw_j A_j'(x)+s\sum_j w_j B_j'(x)\right|
$$
over the rectangle by the mean value theorem. The script differentiates the rational expressions directly. Convexity now requires just the two endpoints $l,h$, with $S=0$ exactly if $l=0$. Adaptive bisection completes the enclosure. The choice of subdivision axis does not enter the inequalities.
