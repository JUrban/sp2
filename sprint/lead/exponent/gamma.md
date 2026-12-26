# An effective dual envelope from a centered gamma window

We give an alternative to the [polynomial envelope](../../a15/README.md) for the crossing pair of [Peng–Wu, §§1–3](https://zenodo.org/records/25408059). The loss here is larger, but well below the available margin on the high-energy contour in the [slit method](../../a14/slit.md). The window regularizes the saddle and allows a positive Fourier inversion in place of the oscillatory primitive estimate.

**Proposition.** Use $p=2/\pi$, $T=1/p$ and the notation of [the operator proof, §§1–2 and 4](README.md). Only the normalized crossing identity and positive Laplace transforms are needed. For any real $m\ge10^{27}$,
$$
 \int_{[0,p]}e^{-mB(x)}\,d\nu(x)+\int_{[p,1]}(ex)^{-m}\,d\nu(x)
 \le m^2\exp(512m^{1/3}).
 \tag{1}
$$

## Window and reduction

Set $k=512$, $h=m^{-1/3}$, $L=k/h$ and
$$
 W(w)=\left(\frac{\exp((1-w)/h)}{1+(1-w)/h}\right)^k,\qquad
 K(x)=\int_{\Re w=1} W(w)\exp(m(D(w)-xZ(w)))\,\frac{dw}{2\pi i}.
$$
The window is holomorphic near the strip, with
$$
 |W(s+iy)|\le e^{L(1-s)}(1+y^2/h^2)^{-k/2}\qquad(0\le s\le1).
$$
For $1\le C\le2$, integrate
$$
 C^{-m} e^{mD(w)}G(Z(w)/C)=e^{mD(1-w)}(1+f(CZ(1-w)))
$$
against $W(w)\,dw/(2\pi i)$ on $\Re w=1$. Leave the constant term there and shift the term with $f$ to $\Re w=0$.
Horizontal closures vanish since $e^{\Re D(w)}$ and $\Re Z(w)$ are both comparable to $1/|y|$ at large heights throughout the strip, by the elementary strip estimates and right-edge formula. The same holds at $1-w$. The inequalities $|f(z)|\le(\Re z)^{-m}$ and $G(t)\le1+t^{-m}$ justify the integrals and interchanges at each fixed $m$, uniformly in $C$. The two boundary moduli give
$$
 \int C^{-m}K(x/C)\,d\nu(x)\le 1+e^L.
$$
Since $|W|$ integrates to less than one on the right with measure $dy/(2\pi)$, using $a=\Re Z(1+iy)/C$ there gives
$$
 |C^{-m} K(x/C)|\le(ex)^{-m}\quad(x>0),\qquad
 \int_{[1,\infty)} C^{-m}|K(x/C)|\,d\nu(x)\le 2 .
$$
Here $a^m e^{-m a x}\le(ex)^{-m}$, and $a^m\int_{[1,\infty)}e^{-m a x}\,d\nu(x)\le 2$ by $G(a)$ for $a\le1$ and comparison to $G(1)$ otherwise.

It suffices to show
$$
 K(x)\ge .001m^{-1/2} e^{-mB(x)}\quad (0\le x\le p),\tag{2}
$$
$$
 \int_1^2 C^{-m} K(x/C)\,\frac{dC}{C}\ge\frac{.1}m(ex)^{-m}
 \quad (p\le x\le1).\tag{3}
$$
Indeed, remove the tail above 1 and integrate the first comparison in $dC/C$. By (2) the contribution below $p$ is nonnegative, so (3) bounds the second integral in (1) by $40m e^L$. Returning to $C=1$ and applying (2) bounds the first by $1000\sqrt m (3+e^L+40m e^L)$. Their sum proves (1).

## The dilation integral by Fourier inversion

Put $J(x)=\int_0^x(et)^m K(t)\,dt/t$. Then the left of (3) equals $(ex)^{-m}(J(x)-J(x/2))$. For $X=Tx$, $a(y)=\tanh(Ty)/(Ty)$, $B_1(y)=\Im D(1+iy)$ and $f_m(u)=e^{-m(u-1-\log u)}/u$ on $u>0$, substitution $u=tTa(y)$ gives
$$
 m J(x)=\int_{\mathbb R}W(1+iy)e^{im B_1(y)}
 \left(m\int_0^{X a(y)} f_m(u)e^{-imyu}\,du\right)\frac{dy}{2\pi}.
 \tag{4}
$$
This interchange is absolute since $f_m$ is integrable. Differentiation gives $B_1'(y)=\pi y/\sinh(\pi y)$. Thus $|B_1(y)-y|\le .55|y|^3$ since $1-z/\sinh z\le z^2/6$ by the series. Likewise $0\le 1-a(y)\le(Ty)^2/3$, by integrating $1-\tanh^2 t$.

For $1\le X\le T$, replace $B_1(y)$ by $y$ and the cutoff by $X$. Since $f_m$ is unimodal of height at most $2$, the inner expression in parentheses is at most $4/|y|$ in modulus by integration by parts. The phase and cutoff changes therefore cost at most $(4\cdot.55+2T^3/3)m y^2<5m y^2$ before applying the window. Their combined cost is below $.01$ since
$$
 \frac{5m h^3}{2\pi}\int_{\mathbb R}v^2(1+v^2)^{-k/2}\,dv < .01 .
$$
Indeed, integrate by parts once, giving the integral of $(1+v^2)^{-255}$ divided by $510$, less than $\pi/510$.

Now $W(1+iy)$ is exactly the characteristic function of $(G-k)/h$, with $G$ a gamma variable of density $g(v)=v^{k-1}e^{-v}/\Gamma(k)$ for $v>0$, zero otherwise. Fourier inversion gives for the modified (4)
$$
 \int_0^X m h f_m(u)\,g(k+mh(u-1))\,du .
$$
This is nonnegative, and the range $-\sqrt k\le mh(u-1)\le0$ alone contributes at least $.18$. Indeed there $f_m(u)\ge .9$ by $m(1-u)^2\le kh$ and $u\ge.99$. Also $g(k)\ge .39/\sqrt k$ by Stirling's bound with error $1/(12k)$, and for $0\le r\le\sqrt k$,
$$
 \log\frac{g(k-r)}{g(k)}=(k-1)\log(1-r/k)+r
 \ge-\frac1{2(1-1/\sqrt k)}>-.53 .
$$
So $g(k-r)\ge .2/\sqrt k$. Finally for $x/2\le1/2$ the cutoff in the unmodified (4) is at most $T/2<.79$, where $f_m(u)\le e^{1-.02(m-1)}$ by extracting $m-1$ powers. This gives $|mJ(x/2)|<.01$. The resulting lower bound proves (3).

## The saddle including the turning point

For $0\le x\le p$ put $F=D-xZ$. Choose $s\in[0,1]$ satisfying
$$
 m F'(s)=\frac{kv}{h d},\qquad v=1-s,\quad d=v+h .
$$
This follows by the signs at 0 and 1, and is the saddle condition for the full integrand. Then $0\le P(s)-x\le 2kv/(m h d)$ since $Z'(s)>1/2$. In particular $0\le p-x\le v^2+2kv/(m h d)$ by (4) of the operator proof. We have $W(s)\ge1$ and $F(s)\ge -B(x)$ by minimizing $F$ over the real segment.

The unperturbed drop with $x=P(s)$ from [the strip estimates](../../a12/descent.md) can only increase when $x$ is reduced, since $\Re Z(s+iy)\le Z(s)$. Thus
$$
 F(s)-\Re F(s+iy)\ge \frac v{1000}\min(y^2,1),\qquad
 F(s)-\Re F(s+iy)\ge .1v y^2\quad(|y|\le.001).
$$
For the second inequality, the vertical derivative of the drop for $0\le y\le.001$ is at least $.4v y\Re Z'(s+iy)\ge .4v y(p-.038)$ by the same proof and $Z'(s)\ge p$. The latter follows since $\Im Z'>0$ for positive heights gives $Z''\ge0$ on the real segment. All these weak inequalities apply also at $s=1$.

Move $K$ to $\Re w=s$, divide by $W(s)e^{mF(s)}/(2\pi\sqrt M)$ and substitute $u=\sqrt M y$, where
$$
 M=mv+k/d^2,\quad \theta=k/(d^2 M),\qquad
 a=\frac{m F''(s)}{2M}+\frac{\theta}{2}.
$$
The resulting real integral will be compared to $\int_{\mathbb R}e^{-au^2}du$.

Use the following two ranges, with $y_0$ the limit on the local comparison.

| Range | $y_0$ | Bound $J_3$ for the third derivative on the local segment | Upper bound on $a$ |
|---|---|---|---|
| $v\le10^{-5}$ | $d$ | 2 | 1.1 |
| $v>10^{-5}$ | $10^{-5}$ | 388 | 220 |

Indeed $|F'''|\le388$ by the strip bounds, $|F^{(4)}|\le4000$ by the same radius $.4$ Cauchy estimate, and
$$
 F''(1)=(p-x)Z''(1),\qquad F'''(1)=-2T^2/3+(p-x)Z'''(1).
$$
Hence $|F'''|\le2$ throughout the distance $2\cdot10^{-5}$ neighborhood of 1 in the first case. To bound $F''(s)$ above, integrate from 1, using $F''(1)\le38v(v+2kh)$ and the corresponding third derivative bounds. This gives both stated bounds on $a$. Also $a\ge .1(1-\theta)+\theta/2$ by the drop inequality.

On $|y|\le y_0$, the exact normalized integrand has modulus
$$
 e^{m(\Re F(s+iy)-F(s))}(1+y^2/d^2)^{-k/2}\le e^{-c u^2},
 \qquad c=.1+.15\theta,
$$
using $\log(1+t)\ge t/2$ on $[0,1]$. The same majorant holds for $e^{-au^2}$. The logarithms differ by at most $(m J_3/6+k/(3d^3))|y|^3$ by Taylor expansion and cancellation of the linear term. For the window use $|d-iy|\ge d$ in the bound on the third derivative of its logarithm.
Interpolating linearly between these logarithms and using the cubic absolute Gaussian moment bounds the integrated error by
$$
 \frac{mJ_3}{6 M^{3/2}c^2}+\frac{\theta^{3/2}}{3\sqrt{k}\,c^2}.
$$
For $v\le10^{-5}$ this is below 1. Indeed
$$
 M h^2=v/h+k/(1+v/h)^2\ge 3(k/4)^{1/3}-1>14
$$
by minimization. The first term is at most $100/(3\cdot14^{3/2})$, and $\theta^{3/2}/c^2\le16$ by differentiation on $[0,1]$. For $v>10^{-5}$ it is below $.007$ by $m v^3\ge 10^{12}$ and $\theta\le k/(m v^3)$.

Both tails beyond $|y|=y_0$ cost below $.001$ each. For the Gaussian use $a\ge.1$ and $M y_0^2\ge512$. For the exact integral in the first case, bound the window ratio by $2^{-200}(1+y^2/d^2)^{-1}$ and use the drop everywhere. This costs at most
$$
 \pi\,2^{-200}\sqrt{k+mv d^2}\,e^{-mv d^2/1000}<.001 .
$$
In the second case the same integral is at most $\pi d\sqrt M e^{-10^{-13}mv}<.001$, since $M\le2m$ and $v>10^{-5}$.

The two Gaussian integrals have lower bounds $\sqrt{\pi/1.1}$ and $\sqrt{\pi/220}$, respectively. In either case the normalized integral exceeds $.1$. Restoring its prefactor and using $M\le2m$ gives (2) and completes the proof.
