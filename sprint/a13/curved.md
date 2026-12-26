# Curved interpolation and a gain of $3\cdot10^{-25}$ bits

Combine [Astra 04's two-direction shift](../a04/packets.md), the [variable-width packets and operator norm](packets.md), the [movable lower edge](interpolation.md) and [Astra 14's Poisson tilt](../a14/README.md). Here a holomorphic exponential correction bends the left edge so it stays in the packet region while the far end of the strip starts further left. All new numerical comparisons use [Arb enclosures](curved.py), including the integral for the left edge.

## Statement

Let $n=2m$, $X$ be a finite nonempty $r$-separated family, $q=\pi r^2/m\ge.6366$ and $M=1$ in the [real Gaussian comparison](../lead/exponent/arc.md#the-two-copy-inequality). For a real nonnegative unit vector $u$, let $S(z)=u^\top A_z u$ where $A_z=(\exp(-\pi z\|X_j-X_k\|^2))_{jk}$, and $f=S-1$. Write
$$
 Y_0=6.132,\qquad Z(w)=\frac w{1-w}\cot(\pi w/2),\qquad
 A(Y)=1.98Y^2 e^{-2\pi Y}(1-e^{-\pi(Y-Y_0)})^2
 \quad(Y_0\le Y\le Y_0+1).
$$
For all sufficiently large $n$, uniformly on this arc and $|z-Z(1\pm iY)|\le10^{-16}$,
$$
 (\Re z)^m |f(z)|\le 4\exp(-mA(Y)). \tag{1}
$$
In particular the [Poisson conversion theorem](../a14/README.md#conversion-theorem) gives for unrestricted packings
$$
 \liminf_{n\to\infty}-\frac{\log_2\Delta_n}{n}\ge\tfrac12\log_2(2\pi/e)+3\cdot10^{-25}.
$$
The last implication uses Peng–Wu Proposition 2 as in the conversion theorem and the [finite-set normalization argument](../a14/packing.md#normalization-of-finite-sets).

## Packet region

For $z=a+ib$, $\rho=|z|$, $D=b/a$, we use
$$
 [2(\rho-b)]^{m/2}\|A_z\|_{2\to2}\le3
 \quad\text{when}\quad
 0<a\le1,\quad 1\le\rho\le D,\quad
 \rho(D-1/D)/4\ge .92615. \tag{2}
$$
For $D\ge3.96$ this is estimate (3) of the [two-direction shift](../a04/packets.md#variable-widths-and-the-operator-norm). For $D<3.96$ the same argument applies because its scaled coefficient $C$ exceeds $C_0=.926143374$, while both $t=\rho/D$ and $\rho\ell=\rho/(D+\sqrt{1+D^2})$ are at least their values at $D=3.96$, $\rho=1$. They are still at most 1, and the proof's denominator and logarithmic cost can only decrease.

As in [the movable edge argument](interpolation.md), for $w=x+iy$, $x\ge3$, $0\le y\le.5$, set $z=i+1/w$ and
$$
 V(w)=\frac1m\log\frac{|w|^{-m}|S(z)|}3 .
$$
Here $D=x-y(1-y)/x$, $\rho^2=1+(1-2y)/(x^2+y^2)$. The real bound gives $V(w)\le y^2/(2x^2)$, and (2) also gives $V(w)\le(.5-y)^2/(2x^2)$ wherever its hypotheses hold, by the algebra in the movable edge argument.

## A bent left edge

Let $X_0=3.972$, $h=.059$. Given $0\le\delta\le4\cdot10^{-7}$, put $H=.5-\delta$. On $\zeta=\xi+i\eta$ with $\xi\ge X_0$, $\delta\le\eta\le.5$, set
$$
 \Phi(\zeta)=\zeta-h\exp(-\pi(\zeta-X_0-i\delta)/H).
$$
It maps both horizontal edges into their respective horizontal lines. Its derivative differs from 1 by at most $\pi h/H<.371$, so $\Im\Phi$ increases vertically, and its image lies within $x>3$, $\delta\le y\le.5$. On the upper edge $x\ge X_0+h$ since $x$ increases horizontally. Therefore $D\ge X_0+h-1/(4(X_0+h))>3.96$. On the left edge write
$$
 x(u)=X_0-h\cos(\pi u),\qquad y(u)=\delta+Hu+h\sin(\pi u),\qquad 0\le u\le1.
$$
Here (2) holds throughout. Indeed $D>3.8$ and $\rho(D-1/D)/4>.92615$ by the interval check splitting $u$ into $10^4$ equal pieces and using the whole interval of $\delta$ on each. Thus $V\circ\Phi$ is nonpositive on top and at most
$$
 g(u)=\min(y(u),.5-y(u))^2/(2x(u)^2)
$$
on the left. On the lower edge subtract the harmonic majorant
$$
 h_0(\zeta)=1.00001\,\frac{\delta^2}{2}\Re(\Phi(\zeta)^{-2}).
$$
This function is nonnegative throughout and dominates $V\circ\Phi$ on the lower edge, using $(1-v)/(1+v)^2\ge1-3v$ at $v=(\delta/x)^2$.

Let $G$ be the Poisson integral of $g$ on the left with zero data on the horizontal sides, namely
$$
 G(\zeta)=2\int_0^1 g(u)\sum_{k=1}^\infty t^k
 \sin(k\theta)\sin(k\pi u)\,du,\qquad
 t=e^{-\pi(\xi-X_0)/H},\quad\theta=\pi(\eta-\delta)/H.
$$
Then $V\circ\Phi\le h_0+G$ by the same maximum principle and corner argument as for [the straight strip](interpolation.md). Using $|\sin(k\theta)|\le k\sin\theta$ as there, for $\xi\ge Y_0-.00002$ we have $t<1.4\cdot10^{-6}$ and
$$
 G(\zeta)\le .00666\,(\eta-\delta)e^{-2\pi(\xi-X_0)} . \tag{3}
$$
The coefficient is bounded above by
$$
 \frac{\pi}{H}\frac{1+t}{(1-t)^3}\int_0^1 2g(u)\sin(\pi u)\,du
 <.00666.
$$
The same interval partition bounds this integral by summing enclosures of the integrand times the subinterval lengths.

## Evaluation

By conjugation take the positive arc. With $d=1-\Im z$, $a=\Re z$, $w=1/(z-i)=x+iy$, we have
$$
 1.9999e^{-\pi Y}<d<2.0001e^{-\pi Y},\quad |aY-1|<10^{-8},\quad
 |x-Y|<10^{-5},\quad 0<y<4\cdot10^{-7}.
$$
As in the straight strip these follow from $Z(1+iY)=\tanh(\pi Y/2)(1/Y+i)$, $x=a/(a^2+d^2)$ and $y=d/(a^2+d^2)$. Put $B=y^2/(2x^2)=d^2/(2a^2)>1.99Y^2e^{-2\pi Y}$.

Set $v=e^{-\pi(Y-Y_0)}$, $\delta=.99vy$. The equation $\Phi(\zeta)=w$ has a solution in the radius $10^{-7}$ closed disk around $w$. Indeed $\zeta\mapsto w+h\exp(-\pi(\zeta-X_0-i\delta)/H)$ maps this disk to itself and has derivative of modulus below $10^{-6}$ there since $\xi\ge Y_0-.00002$. At the solution, $\delta<\eta<.5$ by vertical monotonicity of $\Im\Phi$ at fixed $\xi$. Thus $\eta\le y$ and $\xi\ge x$ since $\theta$ is small and nonnegative. It follows that
$$
 h_0/B\le1.00001(.99v)^2,\qquad G/B\le 2\cdot.99v(1-.99v)
$$
using $x^2/y\le1/d$ and $.00666\exp(\pi(2X_0+.00002-Y_0))/1.9999<.99$. Since $\log(|w|/x)\ge.99999 B$ and
$$
 .99999-1.00001(.99v)^2-2\cdot.99v(1-.99v)\ge.999(1-v)^2
$$
by concavity of the difference and the two endpoints, we have $a^m|S|\le3\exp(-m A(Y))$. The diagonal costs at most $.17^m$ and $A(Y)\le10^{-6}$, proving (1).

## Conversion

Extend $A$ by evenness and zero elsewhere. The [tilt proof](../a14/README.md) applies with $b_*=4.25\cdot10^{-25}$ since $|Z(1+2b_*+iY)-Z(1+iY)|\le16 b_*<10^{-16}$ and, as in [Astra 14's computation](../a14/packing.md),
$$
 \frac\pi2\int_{\mathbb R}\frac{A(Y)}{\cosh(\pi Y)-1}\,dY
 \ge 3.96\pi e^{-3\pi Y_0}
 \int_0^1(Y_0+t)^2e^{-3\pi t}(1-e^{-\pi t})^2dt>4.27\cdot10^{-25}.
$$
The conversion theorem therefore excludes $q\ge(2/\pi)(1-.99b_*)$ in the jointly normalized finite extremal families with $M=1$ used there. The resulting bit gain is at least $.99 b_*/(2\log 2)>3\cdot10^{-25}$.
