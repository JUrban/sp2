# An explicit packing exponent of 0.60440286

Write $\Delta_n$ for supremal upper occupied volume fraction among packings of congruent balls in Euclidean $n$-space. Using the [ratio 2.0315 packet](../../a37/ratio/) gives
$$
 \boxed{\Delta_n<2^{-0.60440286\,n}\qquad(n\ge 2\cdot10^{16}).}
$$
This is an unrestricted bound. The proof uses the [two-scale crossing estimate](crossing.md) and the [displaced-pole construction](../shallow/). We spell out the changes below. The following smaller thresholds also work with the indicated lower bounds on $-\log_2(\Delta_n)/n$. All rounding is down. The proof applies to odd and even dimensions.

| Dimension at least | Exponent strictly greater than |
|---:|---:|
| $2\cdot10^{12}$ | 0.60440184619 |
| $4\cdot10^{12}$ | 0.60440231270 |
| $2\cdot10^{13}$ | 0.60440272990 |
| $2\cdot10^{14}$ | 0.60440284142 |
| $2\cdot10^{15}$ | 0.60440285489 |
| $2\cdot10^{16}$ | 0.60440286166 |
| $2\cdot10^{20}$ | 0.60440286186 |

## Height and geometry

Use $Y_0=2.136112$, $A=\cosh(\pi Y_0)$, $c=.312429$ and $t_*=.001219$. Then $410<A<410.7$, $e^{-\pi Y_0}<t_*$ and $c<C_-(Y_0)$ in the [bank estimate](../../a41/slit.md). Use the same functions, notation and units as in [the shallow proof](../shallow/) with the new 21 vertices and 53 triples given in [cert.py](cert.py). Put
$$
 b=U'(0)=1.108977125312\frac{\pi c}{2A^2}.
$$
The pole tests are unchanged. In the folded coordinates $a=X\pm iV$, $r=X/V$, $Q=1+X^2-V^2$ and $P=2(1-r^2)-V^2(1+r^2)^2$, the new directed checks verify
$$
 |a|<.6,\qquad Q>.69,\qquad P>0,\qquad
 .99999P(1+PV^2/2)Q>.968r,\qquad XV<.04\pi Q\cdot.99999 .
$$
Thus the [detour geometry](../spectral/README.md#detour-geometry) gives $Y_0+.242|u|\le Y<2.4$, $|u|<.04$, where $w=1/2-u+iY$. The inverse is regular and the removed regions include all poles with positive real part as before. Each polygon has length at most $.55+2\cdot.253$, so the image has length below $.32$ by $|dw/da|<.3$.


## Cost of a displacement

Write $W=1-\bar w$, $z=Z(W)$, $\sigma=|z|$, $t=e^{-\pi Y}$ and $x=(Y+t/2)/(1-2Yt)$. The midline ratio $x-1/(4x)$ at $Y_0$ exceeds $2.0315$. Its derivative is
$$
 \left(1+\frac1{4x^2}\right)
 \frac{1+t^2-2\pi(Y^2+1/4)t}{(1-2Yt)^2}>1.024
 \qquad(Y_0\le Y\le2.4).
$$
On this same interval we have $0\le\partial_u\log\sigma\le(Y^2+1/4)^{-1}-6.21t<.2005$. Both estimates are checked on 2,700 intervals of width $.0001$. The argument of $z$ is still at least its midline value by the [argument estimate](../spectral/README.md#packet-ratio-and-cost) with $.05>.013$. Consequently $.99<\sigma<1.01$ and
$$
 \Im z/\Re z\ge2.0315+1.024\cdot.242|u|\ge2.0315+1.23(1-\sigma)_+.
$$
This suffices for the new packet.

The curvature $.009$, modulus loss $.4425|u|$ and phase gain $.4(\pi u)^2$ of the shallow proof hold unchanged with $410$ in place of $412$ and the new $t_*$. Hence for
$$
 \gamma=.0045+\frac{.4425^2}{2(1-(.4425\cdot.04)^2)}
 \qquad\text{we have}\qquad
 \frac{\gamma A/c-.4\pi^2}{(.99999\pi)^2}<13.25.
$$
We sharpen the estimate on $u$. Put $\zeta=\sqrt{1+a^2}=s\pm iy$, with $s>0$ and $y\ge0$. Then $sy=XV$, $s^2=Q+y^2$ and $s^2+y^2=|\zeta|^2\le1$ by $P>0$. Thus $y^2\ge X^2V^2$, and the angle identity for $\zeta$ gives
$$
 .99999\pi|u|\le\tanh(\pi Y)\tan(\pi|u|)=\frac{XV}{s^2}
 \le\frac{XV}{Q+X^2V^2}.
$$
With $J$ as in the shallow proof the new directed checks give
$$
 J>0,\qquad J+13.25\frac{XV^2}{(Q+X^2V^2)^2}<.99999 .
$$
Substitution in the same expression for $\Re U$ proves the required bank inequality. These checks cover 28,392 closed subintervals, including the junctions.


## Crossing

The [interior derivative estimates](../paired/README.md#control-inside-the-domain) follow with $410$ in place of $412$. In particular $|\sin(\pi w)/A|^2<.000006$ on the real axis and $\cos(.0001\pi)/1.108977125312>.9$. The same signs and maximum principle apply, since the poles satisfy all the earlier tests and $J>0$ on the polygon. For the upper bound $c/A$ on the detours we use $\Re U\le c/\cosh(\pi Y)-\gamma u^2$.

Put $m=n/2$, $\tau=mb^2$ and
$$
 \eta=\lambda\sqrt b+112b+\frac{3.35+\frac12\log\tau}{\tau},
 \qquad
 \lambda=\begin{cases}
 3.65&10^{12}\le m<10^{16},\\
 2.41&m\ge10^{16}.
 \end{cases}
$$
In the first range apply [the original crossing](../../a55/crossing.md), and in the second use [the two-scale correction](crossing.md). The [detour transfer](../../a55/detour.md) is valid in both. Indeed $q_0=(2/\pi)(1-(1-\eta)b)>.636615$, $\tau>4.45$ and the packet cost on the normalized finite set is at most $300+1<m^2$ including the removal of its diagonal. The packet prefactor on the diagonal is bounded by one since $2(\sigma-\Im z)\le |z-i|^2<1$. This gives
$$
 -\log_2(\Delta_n)/n\ \ge\
 \tfrac12\log_2(2\pi/e)+\frac{(1-\eta)b}{2\log 2}.
$$
The right hand side is increasing, with an upward jump at the change in $\lambda$. The [replay log](cert.log) gives the table above. $\square$

The final contour and transfer checks require only python-flint and assertions enabled. Run `python -B sprint/lead/final/cert.py` from the repository root. The optional shape search uses SciPy and has no role in verification.

