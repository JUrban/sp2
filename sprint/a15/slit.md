# A finite dimension threshold for the slit argument

The [slit method](../a14/slit.md), with the [improved conversion](../a12/slit.md), yields the following finite statement. We use the [polynomial dual envelope](README.md) and [finite spherical-code estimate](radial.md). All logs without a subscript are natural.

**Theorem.** For every integer $n\ge10^{29}$, writing $m=n/2$,
$$
 -\frac{\log_2\Delta_n}{n}\ge\frac12\log_2(2\pi/e)+1.5239\cdot10^{-11}.
$$
More precisely, put
$$
 Y_0=4.0222,\quad c=.318,\quad A=\cosh(\pi Y_0),\quad
 b=\frac{\pi c}{2A^2},\quad \rho=\sqrt b,\quad
 p=2/\pi,\quad q_0=p(1-(1-100\rho)b).
$$
For any finite family of points $X_i\in\mathbb R^n$ separated by at least $r>0$, any real weights $u_i$ and $t>0$,
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}
 \le\left(\frac{m q_0}{\pi r^2 t}\right)^m\sum_i u_i^2.
 \tag{1}
$$
In the contour argument below we allow any $Y_0\ge3.7$, provided the corresponding packet estimate holds and
$$
 m\ge10^{24},\qquad m b^{5/2}\ge\log m.
 \tag{2}
$$
For $Y_0=4.0222$, $2.11357\cdot10^{-11}<b<2.11358\cdot10^{-11}$, and (2) holds for $m\ge5\cdot10^{28}$ by monotonicity of $m/\log m$. A version using only the two-copy packet bound is given below.

## Normalization and packets

Use the [finite-set normalization](../a14/packing.md#normalization-of-finite-sets). If there are at least two points, maximize $t^m$ times the off-diagonal quadratic form in (1) jointly over nonnegative unit weights and $t>0$. The maximum $M_0>0$ exists by compactness of the weights and uniform decay at both ends of the $t$ range for this finite set. Dilate the points by $M_0^{1/(2m)}$. The maximum becomes 1, so that the Gaussian energy constant $M$ in the [packet proof](../lead/exponent/arc.md) is 1 for **all** weights on this set. For the maximizing weights write $f(z)$ for the off-diagonal form at complex $z$. By Gaussian Fourier inversion, as in [the lead argument](../lead/exponent/arc.md#uniformity-over-finite-subsets), this gives a normalized crossing pair with $R(t)=t^mf(t)$ and gap $q=\pi r^2 M_0^{1/m}/m$.

Suppose $q\ge q_0$. Then $q>.6366$. We use the following estimate with $z=Z(1/2+iY)$:
$$
 |z-i|^m |f(z)|\le m^2 \qquad(Y\ge Y_0).
 \tag{3}
$$
Indeed $|z|=1$, $|z-i|<1$ and $\Im z/\Re z\ge Y_0-1/(4Y_0)>3.96$ by the [midline formula](../a14/slit.md#the-unit-circle). The [two-direction packet estimate](../a04/packets.md) holds at these dimensions by [the finite radial bound](radial.md). Its operator version at $|z|=1$ gives $|z-i|^m |1+f(z)|\le3$, and subtracting the diagonal costs at most 1. Alternatively the [dyadic decomposition](../a04/weighted.md) suffices. On a class $h<u_i\le2h$ the squared $H$-norm bound in the packet estimate uses four factors of weights, costing at most $16h^4$ after absolute values. In place of $16M^3 N\ell^{-m}$ this gives $256M^3\ell^{-m}\|u_I\|_4^4$, since $h^4|I|\le\|u_I\|_4^4$. Thus each two-class bound costs at most $512^{1/4}\sqrt2<7$ times the two Euclidean norms at $M=1$. The at most $40m+3$ neighboring shifts, the far-class contribution at most $2^{2-\lceil20m\rceil}(2\sqrt2)^m$ and the diagonal fit (3).

## Fixed estimates from the slit proofs

We use the elementary inequalities of [the slit proof](../a14/slit.md) and [the endpoint descent proof](../a12/slit.md), with the latter parameters. Set $d=2b$, $\lambda=8\rho$, $\eta=100\rho$, $z=w+d$ and
$$
 U(w)=\frac{c}{A}\frac{\sin(\pi w)/A}{1+\sqrt{1-(\sin(\pi w)/A)^2}},
 \quad h(w)=U(w)-\lambda b z-6b^2\frac{z}{.1\rho+z}.
$$
Write $F=D+h$, $F_x=F-xZ$, $X=F'/Z'$, $W(w)=e^{w^2}$. The strip $-d\le\Re w\le1$ has slits at $\Re w=1/2$, $|\Im w|\ge Y_0$. As in those proofs let
$$
 H(w)=W(w)e^{m(D(1-w)+h(w))}f(Z(1-w))
 =W(w)\big(e^{mF(w)}G(Z(w))-e^{m(D(1-w)+h(w))}\big).
$$
We record the needed bounds, valid without a limiting argument in $m$.

* On the left $|H/W|\le e^{mC}$ with $C=(-.5-74\rho)b^2$ by [the improved left-edge estimate](../a12/slit.md#improved-conversion-for-this-slit). On each bank of both slits $|H/W|\le m^2 e^{-4m b^{3/2}}$ by (3), the midline inequality (2) of [the slit proof](../a14/slit.md), and $\Re U\le.636e^{-\pi |\Im w|}$ there.
* On $[-d,1]$, $Z'\ge1/2$, $X$ is strictly increasing with a unique zero $s_0\in(-d,0)$ and $F(s)\ge F(s_0)\ge(-.5-69\rho)b^2$. In fact $s_0>-1.5b$, since $D'(-1.5b)\le-1.5b+44(1.5b)^2$ and $|h'|\le1.01b$ on this real interval.
* For $x=X(s)$ and $v=1-s$ we have
$$
 F_x(s)-\Re F_x(s+iy)\ge (v/2000)\min(y^2,1)\qquad (|y|\le3.5).
 \tag{4}
$$
On the whole strip for $|y|\ge3.5$, $\Re F_x(w)<-1.14$ for $0\le x\le p$, by the bound on $\Re D$ in [the central contour shift](../a14/slit.md#contour-integrals-and-reconstruction), $|U|<6\cdot10^{-6}$ and $\Re Z>0$.

## Cutoff and high energies

Take $x_*=X(1-\rho)$, so all low saddles satisfy $v\ge\rho$. This leaves a useful minimum curvature at finite $m$. In fact
$$
 p-2b\le x_*<p.
$$
Indeed $.5\rho^2\le p-P(1-\rho)\le.55\rho^2$, $Z'(1-\rho)>1$, and $-1.01b\le h'(1-\rho)<0$ by the derivative formula in the slit proof. On $[x_*,p]$ it follows by [the high-energy estimate](../a12/poisson.md#high-energy-cutoff) that $B(x)-1-\log x\le 7 b^{3/2}$, where $B$ is the unperturbed dual weight in the [envelope theorem](README.md).

On the right $\Re h\le-8b^{3/2}$, $\Re D=\log a$ for $a=\Re Z$, and $a^m e^{-mxa}\le(ex)^{-m}$ for $x>0$. Thus the polynomial envelope and its tail estimate above $1$ give
$$
 \int_{(x_*,\infty)} |e^{mF_x(1+iy)}|\,d\nu(x)
 \le (m^2+2)e^{-m b^{3/2}} .
 \tag{5}
$$
The subtracted term in $H/W$ on the right costs at most $e^{-8m b^{3/2}}$.

## A finite saddle estimate

For $0\le x\le x_*$ and $s=X^{-1}(x)$,
$$
 K(x)=\int_{\Re w=1} W(w)e^{mF_x(w)}\frac{dw}{2\pi i}
 \ge .01m^{-1/2}e^{mF_x(s)} .
 \tag{6}
$$
To prove this, move only the part at heights $|y|\le3.5$ to $s$, joining by horizontal segments. No slit is crossed. We have $F_x(s)>-1.01$ since $xZ(s)\le pT=1$ and $F(s)\ge F(s_0)$. Thus the connecting segments and original tails cost at most $4e^{m(F_x(s)-.13)}$ in total.

At $|y|\le.001$ we improve (4) to a drop of $.1v y^2$. For $s\ge0$, the unperturbed derivative of the drop for $y>0$ is at least $.4v y\,(p-.038)$ by [the local estimate in the saddle proof](saddle.md#choice-of-line). For $s<0$ it is at least $y/(1+y^2)-164|s|y$ by [the strip bounds](../a12/descent.md). In either case the perturbation costs at most $4154b v y$ by [the short-height calculation](../a12/slit.md#short-heights). Integration proves the improvement.

For $a=F_x''(s)/(2v)$ we obtain $.1\le a\le220$. For the upper bound when $s\ge0$, $|(D-xZ)''(1)|\le38(p-x)$, $p-x\le .823 v^2+2.02 b$, $|(D-xZ)'''|\le388$ and $|h''(s)|\le1240 b$. Use $b/v\le\rho<1.415\cdot10^{-5}$. For $s<0$ use $|F_x''|\le18+38+1240b$ and $v>1$. Also $|F_x'''(s+iy)|\le400$ on $|y|\le.001$. Indeed $|U'''|\le.036$ by Cauchy's estimate with radius $.1$ using $|U|\le c/A<6\cdot10^{-6}$, and the rational term has third derivative bounded by $36000\rho$. The same bound on $U$ is valid on the enlarged disks by its square-root formula.

Put $l=(m v)^{-1/2}$ and substitute $y=l u$ on the saddle line. After division by $l\exp(s^2+mF_x(s))/(2\pi)$ the integral is within $.02$ of $\sqrt{\pi/a}$. In detail, for $|y|\le.001$ the exact and Gaussian integrands are bounded by $e^{-.1u^2}$. The difference of their exponents costs at most $2.1l|u|+l^2u^2+67m l^3|u|^3$. Integration along the straight segment between the exponents and then in $u$ gives an error at most
$$
 21l+30l^2+6700/\sqrt{m v^3}<.014 ,
$$
since $m v^3\ge m b^{3/2}\ge(\log m)/b>2.7\cdot10^{11}$. For the remaining exact part of the central vertical use (4), costing at most $2\sqrt\pi l^{-1}\exp(-10^{-6}mv/2000)$ after division. This, the omitted Gaussian tail for $|u|>.001/l$, and the divided horizontal and original tail estimates together cost less than $.001$ by $m v\ge m\sqrt b\ge m^{4/5}$ from (2) and $v\le1+2b$. The integral is real by conjugation. Since $\sqrt{\pi/220}>.119$, restoring the prefactor gives (6).

## Reconstruction

For the full $H$ use the cut contour of [the slit proof](../a14/slit.md#contour-integrals-and-reconstruction) including both banks of both cuts. Each complete vertical window integral of $|W|$ with measure $dy/(2\pi)$ is at most 1. The bank, high-energy and subtracted bounds together cost less than $m^{-10}e^{mC}$ by (2), (5) and $b<2\cdot10^{-10}$. With the left edge this gives $\int_{[0,x_*]} K(x)\,d\nu(x)\le2 e^{mC}$. By (6),
$$
 \int_{[0,x_*]} e^{mF_x(s_x)}\,d\nu(x)\le200\sqrt m e^{mC}\le m e^{mC},\qquad s_x=X^{-1}(x).
 \tag{7}
$$

Now use Cauchy's formula for $H$ with a pole at real $-b\le u\le3/4$. On the original boundary pieces $|w-u|^{-1}\le1/b\le m$, so the preceding absolute bounds for the left edge, banks, high energies and subtracted term cost at most $2m e^{mC}$. In each remaining low-energy integral on the right move the central part to $s_x-1/m$ if $s_x<u$, and to $s_x+1/m$ otherwise. Both lines are in the strip by $-1.5b<s_x\le1-\rho$, and the denominator costs at most $m$. On this central rectangle $|F_x'|\le16$ by $|D'|\le7$, $|Z'|\le8$, the rational formula for $h$ and the radius $.1$ Cauchy bound on $U'$ below height $3.5$ in absolute value. Thus the shifted integral, including the connectors and the two tails, costs at most $m(e^{16}+4)e^{mF_x(s_x)}\le m^{3/2}e^{mF_x(s_x)}$ by (4). The shifts depend measurably on $x$ and give a residue precisely for $s_x<u$.

As $H(u)=W(u)e^{mF(u)}R(1/Z(u))$, the integrated shifted remainder after division costs at most $m^{5/2}e^{m(C-F(s_0))}$ by (7). For the residue, $-xZ(u)\le F_x(s_x)-F(s_0)$ by monotonicity of $Z$. Including all three parts,
$$
 R(1/Z(u))\le (2m+m^{5/2}+m)e^{m(C-F(s_0))}
 \le m^3 e^{-5mb^{5/2}}\le m^{-2}.
$$
For $t\le t_2=1/Z(3/4)<.81$ monotonicity gives $R(t)\le G(1/t_2)=t_2^m+R(t_2)$. For $t\ge t_1=1/Z(-b)=Z(1+b)$ we have $q_0 t_1\ge1+100\rho b-14b^2>1$ by Taylor's estimate at $1$. Thus $R(t)\le\exp(-m I(q_0 t_1))<1$, where $I(v)=v-1-\log v$. Together these contradict the normalized supremum 1.

## Consequences

Undoing the dilation and taking absolute values of arbitrary weights proves (1), with the singleton case immediate. Using the fixed-dimensional periodic approximation and Gaussian limit in [the lead density argument](../lead/exponent/README.md#6-density) gives
$$
 \Delta_n\le\frac{(m q_0/4)^m}{\Gamma(1+m)}\le (e q_0/4)^m.
$$
Indeed integrating $t^m e^{-t}$ on $[m,m+2]$ alone gives at least $2(m/e)^m e^{-2/m}$ using $\log(1+u)\ge u-u^2/2$ for $u\ge0$. The resulting bit gain per dimension is at least $(1-100\rho)b/(2\log 2)>1.5239\cdot10^{-11}$.

For a simpler variant take $Y_0=4.2943$, so $Y_0-1/(4Y_0)>2+\sqrt5$ and (3) follows from the [two-copy bound](../lead/exponent/arc.md) and [dyadic weights](../a04/weighted.md) alone. Here $n\ge10^{31}$ ensures (2), and the gain exceeds $2.7579\cdot10^{-12}$.
