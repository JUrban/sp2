# An explicit packing and real Gaussian operator consequence

Combining the [Poisson tilt](README.md), [weighted packet reduction](../a04/weighted.md), [displacement split](../a13/packets.md) and [movable lower edge](../a13/interpolation.md) gives
$$
 \liminf_{n\to\infty}-\frac{\log_2\Delta_n}{n}\ge\tfrac12\log_2(2\pi/e)+9\cdot10^{-28}.
$$
The parameter is $b=1.265\cdot10^{-27}$. In the real Gaussian operator inequality of [the lead](../lead/exponent/README.md) one may take $p-\delta=p(1-.99 b)$. The proof uses the elementary and unperturbed bounds in [Astra 12](../a12/descent.md), Peng–Wu Proposition 2 and the cited packet results. The [interval checks](check.py) verify constants only. All claims are asymptotic.

## Normalization of finite sets

On a fixed finite set $X$ of at least two points separated by $r>0$ maximize
$$
 t^m\sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}
$$
jointly over $t>0$ and nonnegative unit weights $u$. This positive maximum $M_0$ exists since both endpoint limits are zero uniformly in $u$ for the given finite set. Dilate the set by $M_0^{1/(2m)}$, so the maximum becomes 1. In particular for the maximizing weights the off-diagonal sum $f$ defines a normalized crossing pair by Gaussian Fourier inversion, as in [the lead](../lead/exponent/arc.md#uniformity-over-finite-subsets). On this dilated set the Gaussian quadratic form bound with $M=1$ holds for **all** nonnegative weights. We require no comparison of the gaps of different weighted families.

Assume $q=\pi r^2 M_0^{1/m}/m\ge p(1-.99 b)$ in an unbounded sequence of dimensions. We have $q>.636$. Proving a contradiction yields the claimed operator bound by undoing dilation and taking absolute values of arbitrary real weights. A singleton satisfies the operator bound directly. Passing to growing periodic boxes with equal weights and then taking $t\downarrow0$ as in Peng–Wu §§1 and 8 bounds the center density to the power $1/m$ by $m p(1-.99 b)/(\pi r^2)$. Their packing density formula, Stirling and periodic approximation give the bit gain $.99 b/(2\log 2)>9\cdot10^{-28}$.

## Weighted packet bound and interpolation

Take the [weighted proof](../a04/weighted.md), replacing the argument for the norm of $H$ by the [displacement split](../a13/packets.md) when $4.075\le D<2+\sqrt5$. Both the short and long comparisons in that split bound a quadratic expression on weights $c_{ik}$ by Gaussian kernels on $i,j$ applied to $r_i=(\sum_k c_{ik}^2)^{1/2}$. These comparisons work unchanged for nonnegative symmetric weights $u_i u_k c_{ik}$ on $I^2$ since the interchanges use only symmetry. The last norm bound then uses $\sum_i r_i^2\le2\ell^{-m}\|u_I\|_4^4$, as in the weighted proof. Thus the factor $2\sqrt2$ in the two-class bound can be replaced by $3\sqrt2$, and the dyadic argument gives the upper bound $300m+50$ for $[2(1-\Im z)]^{m/2}|1+f(z)|$ on this enlarged unit-circle arc. Indeed $3\sqrt2(2\lceil20m\rceil+1)$ plus the far-class contribution fits this bound. This uses $M=1$.

Set $Y_0=6.77$ and take $Y_0\le Y\le Y_0+1$. For $z=Z(1+2b+iY)=a+i(1-D_0)$ let $w=1/(z-i)=x+iy$, $R=a^2+D_0^2$. Thus $x=a/R$ and $y=D_0/R$. The difference from $Z(1+iY)$ is at most $16b$ by the derivative bound in [the tilt proof](README.md). With $E(Y)=Y^2e^{-2\pi Y}$ we have
$$
 1.9999 e^{-\pi Y}<D_0<2.0001 e^{-\pi Y},\quad |aY-1|<10^{-8},
 \quad |x-Y|<10^{-5},\quad 0<y<10^{-7},
 \quad Q=\frac{y^2}{2x^2}=\frac{D_0^2}{2a^2}>1.99 E(Y).
$$
These follow directly from the edge formula for $Z$, as in [the movable edge proof](../a13/interpolation.md).

In that proof take $x_0=4.136$ and set $V(w)=m^{-1}\log(|w|^{-m}|1+f(i+1/w)|/(300m+50))$. The estimates up to its (2) hold since the top bound just proved applies and $V$ tends uniformly to $-\infty$ at infinity for each fixed set. The same coefficient $.0175$ holds from $x\ge6.77-10^{-5}$ by its sine-integral estimate (see [checks](check.py)). For each evaluation point use the lower edge $\delta=.98 u y$ with $u=e^{-\pi(Y-Y_0)}$. The harmonic contributions from that proof satisfy
$$
 h/Q\le1.0001(.98u)^2,\qquad
 G/Q\le 2\cdot.981 u(1-.98u).
$$
Indeed $x^2/y\le1/D_0$ and
$.0175\exp(\pi(2x_0+.00002-Y_0))/1.9999<.981$.
As $\log(|w|/x)\ge.9999Q$,
$$
 .9999-1.0001(.98u)^2-2\cdot.981u(1-.98u)\ge.999(1-u)^2
$$
by concavity of the difference and the two endpoint values. Multiplying back and subtracting the diagonal (cost $a^m\le.15^m$) yields the hypothesis of the conversion theorem with even profile
$$
 A(Y)=1.98 Y^2e^{-2\pi Y}\big(1-e^{-\pi(Y-Y_0)}\big)^2\qquad(Y_0\le Y\le Y_0+1)
$$
and zero outside these arcs, including the reflected arc in the definition by evenness.

Finally $1/(\cosh(\pi Y)-1)\ge2e^{-\pi Y}$ gives
$$
 B\ge3.96\pi e^{-3\pi Y_0}\int_0^1(Y_0+t)^2e^{-3\pi t}(1-e^{-\pi t})^2dt
 >1.266\cdot10^{-27}>b.
$$
This integral is checked by elementary antiderivatives in [check.py](check.py). The conversion theorem gives the desired contradiction.
