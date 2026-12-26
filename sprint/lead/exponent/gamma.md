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
