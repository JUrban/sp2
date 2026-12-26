# Shallower packet contours improve the unrestricted exponent

Let $\Delta_n$ be the supremal fraction of Euclidean space coverable by a packing of congruent balls in dimension $n$. Then
$$
 \boxed{\Delta_n<2^{-0.60440283\,n}\qquad(n\ge 2\cdot10^{16}).}
$$
In addition $\Delta_n<2^{-0.6044028\,n}$ from $n=2\cdot10^{14}$. Both results use [the 2.033 packet](../../a37/improve/) and the [effective crossing theorem](../../a55/crossing.md). The coefficient added to $\frac12\log_2(2\pi/e)$ is as follows, rounded down in units of $10^{-6}$.

| Minimum dimension | Gain in millionths |
|---:|---:|
| $2\cdot10^{12}$ | 1.266797 |
| $4\cdot10^{12}$ | 1.737374 |
| $2\cdot10^{13}$ | 2.158315 |
| $2\cdot10^{14}$ | 2.270887 |
| $2\cdot10^{15}$ | 2.284486 |
| $2\cdot10^{16}$ | 2.286080 |
| $2\cdot10^{20}$ | 2.286286 |

We make three changes to the [displaced-pole proof](../paired/). We use [a37's shallower slope](../../a37/improve/slope.md), keep the negative term in the radial derivative, and retain the slack from the argument of the folded coordinate. The new polygon and pole data are in [cert.py](cert.py). Run with python-flint and assertions enabled to reproduce [the log](cert.log).

## The path

Keep $Y_0=2.13758$, $A=\cosh(\pi Y_0)$, $c=.3124486$ and use all notation and normalization from the displaced-pole proof. In particular
$$
 v=\sin(\pi w)/A,\quad \zeta=1/v,\quad a=\sqrt{1-v^2}/v=X\pm iV,\quad j=\zeta-a .
$$
Use the 21 vertices, in $(V,X)$ order, from the script divided by $10^5$, and the 53 triples $(B,T,d)$ divided by $10^{12}$. With the same rational tilt
$$
 U(w)=\frac{c}{A}\left[j+\sum d\left(
 \frac a{a^2-(T+iB)^2}+\frac a{a^2-(T-iB)^2}\right)\right]
$$
we get $b=U'(0)=1.106505369520\,\pi c/(2A^2)$.

The checker verifies $T<X(B)$, $0<T<B<.55$, $T^2+B^2<.345$, and $|1+(T+iB)^2|<1$. In particular $B+T<1$. Put $r=X/V$ with its limiting value at zero, $P=2(1-r^2)-V^2(1+r^2)^2$, and $Q=1+X^2-V^2$. The new checks on the full segments are
$$
 |a|<.6,\quad Q>.69,\quad P>0,\quad
 .99999P(1+PV^2/2)Q>1.024r,\quad XV<.04\pi Q\cdot.99999 .
$$
These imply $Y_0+.256|u|\le Y<2.4$ and $|u|<.04$ by the [detour geometry](../spectral/README.md#detour-geometry) for $w=1/2-u+iY$ on the upper boundary. The inverse coordinate and removal of the poles use $r<1$, $P>0$ and $Q>.69$, as before. In the spectral variable $z=Z(W)$, $W=1-\bar w$ and $\sigma=|z|$, the old derivative bounds still give $.99<\sigma<1.01$ and
$$
 \Im z/\Re z\ge2.033+.256|u|\ge2.033+1.23(1-\sigma)_+
$$
since $1.23\cdot.208<.256$. Thus the [packet extension](../../a37/improve/slope.md) applies with the same operator constant 60.

## Two savings on the banks

Write $t=e^{-\pi Y}$ and $\xi=e^{i\pi W}$. Keeping the sign of the correction in the [radial derivative](../spectral/README.md#packet-ratio-and-cost) gives
$$
 0\le \partial_u\log\sigma
 \le (Y^2+1/4)^{-1}
      -2\pi t\cos(\pi u)(1+t^2)/|1-\xi^2|^2
 \le (Y^2+1/4)^{-1}-6.21t.
$$
This holds on the entire horizontal segment from zero displacement. Thus
$$
 \frac{|\sigma-1|}{|z-i|}=
 2\sinh(|\log\sigma|/2)
 \frac{\sqrt{|W(W-1)(1-\xi^2)|}}{|1+(2W-1)\xi|}
 \le .4425|u|.
$$
Indeed use $|W(W-1)|\le Y^2+1/4+u^2$, $|2W-1|<5$ and $\sinh x\le1.00001x$ up to $.208\cdot.04/2$. The scalar check uses 2,700 intervals of width $10^{-4}$ in $Y$. By the same $.009$ curvature bound for $\log|z-i|-\Re D(W)$,
$$
 \tfrac12\log(2(\sigma-\Im z))-\Re D(W)
 \ge \frac c{\cosh(\pi Y)}-\gamma u^2,\qquad
 \gamma=.0045+\frac{.4425^2}{2(1-(.4425\cdot.04)^2)} .
$$
Here $2(\sigma-\Im z)=|z-i|^2-(\sigma-1)^2$.

The second saving uses the phase of $\zeta$. Let $x=\pi|u|$. We have
$$
 \frac A{\cosh(\pi Y)}=|\zeta|\sqrt{1-\sin^2 x/\cosh^2(\pi Y)},\qquad
 \Re\zeta=\frac{|\zeta|}{\sqrt{1+\tanh^2(\pi Y)\tan^2 x}}.
$$
Since $|\zeta|\ge\sqrt Q$ and $1/\sqrt{1+s}\le1-s/2+3s^2/8$ for $s\ge0$, these imply
$$
 \frac A{\cosh(\pi Y)}-\Re\zeta
 \ge\sqrt{.69}\left(\frac{.99999^2}2-\frac38(.04\pi)^2-\frac1{412^2}\right)x^2>.4x^2
$$
when $x\ne0$, with equality throughout at zero.

For $S_\pm=X^2+(V\pm B)^2-T^2$, put
$$
 J=\sum d\sum_{\pm}\frac{S_\pm}{S_\pm^2+4T^2(V\pm B)^2}.
$$
The 28,781 interval checks give $J>0$ and $J+13.35 XV^2/Q^2<.99999$. Since
$$
 \frac{\gamma A/c-.4\pi^2}{(.99999\pi)^2}<13.35,\qquad
 |u|\le\frac{XV}{.99999\pi Q},
$$
we conclude
$$
 \Re U=\frac cA\left(\Re\zeta-X+XJ\right)
 \le \frac c{\cosh(\pi Y)}-\gamma u^2.
$$
This suffices on the new detours. The straight banks have $X=0$, with the rational correction purely imaginary.

## Transfer

The [interior derivative estimates](../paired/README.md#control-inside-the-domain) hold with the same constants. In particular $0\le\Re U\le c/A$ on the retained strip, since $J>0$, $\Re j\ge0$ on the new boundary and the upper bound was just proved. The derivative comparison near the right endpoint needs $\cos(.0001\pi)/(1+4\sum d)>.9$, verified with the new sum. The polygon length is at most $.55+2\cdot.25195$, so its image has length below $.32$ since $|dw/da|<.3$. The [finite transfer](../../a55/detour.md) is unchanged. For $m=n/2$ and $\tau=mb^2$ the [crossing estimate](../../a55/crossing.md) now gives gain at least
$$
 \frac b{2\log 2}\left(1-3.65\sqrt b-112b-\frac{3.35+\frac12\log\tau}{\tau}\right).
$$
All size constraints still hold and the expression increases with $m$. Directed substitution gives the table. $\square$

The [optional search](search.py) chooses a candidate polygon just inside the geometry constraints, places new poles on a grid inside it, and moves the previous poles with the boundary. It maximizes slope over nonnegative weights by linear programming with successively added test points. A second fit uses at most 60 of these poles and reduces the weights slightly to leave room for verification. The interval proof only uses the stored integer data.
