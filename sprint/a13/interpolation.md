# A movable lower edge for half-strip interpolation

Use the notation of [the lead argument](../lead/exponent/arc.md) and the [displacement split](packets.md). Choose $6.5\le U\le13$ and write $E(Y)=Y^2e^{-2\pi Y}$. Then for all sufficiently large $n$ and all normalized periodic packings with
$$
 q\ge 2/\pi-.0001 E(U)
$$
the per-center sum satisfies
$$
 (\Re z)^m |f(z)|\le \exp(-.01m E(Y))\quad
 \text{if}\quad |z-Z(1\pm iY)|\le 10^{-30},\qquad 6.5\le Y\le U. \tag{1}
$$
In particular $U=7.5$ allows $q\ge2/\pi-1.9\cdot10^{-23}$ and gives a uniform saving in the natural logarithm divided by $m$ of at least $1.9\cdot10^{-21}$.

## Finite sums

Take $q\ge.636$. Write $w=x+iy$, $z=i+1/w$ and $x_0=4.136$. Define the subharmonic function
$$
 V(w)=\frac1m\log\frac{|w|^{-m}|S(z)|}{3MN}.
$$
For $x\ge x_0$, the real bound gives $V(w)\le \log(|w|/x)\le y^2/(2x^2)$, since $a=\Re z=x/|w|^2<1$. The [variable-width packet bound](packets.md#variable-widths-beyond-the-unit-circle) gives a second obstacle on $0\le y\le.5$. Indeed $D=x-y(1-y)/x>4.075$, $1\le\rho=|z|\le 1+1/x<D$ and
$$
 V(w)\le -\tfrac12\log(2(\rho-b)|w|^2)
 \le \frac{(.5-y)^2}{2x^2},\qquad b=\Im z.
$$
To check the latter inequality put $d_0=.5-y$ and $J=x^2+.25$. Then
$$
 2(\rho-b)|w|^2=1-\frac{2d_0^2}{J+d_0^2+\sqrt{(J+d_0^2)^2-d_0^2}}
 \ge 1-\frac{d_0^2}{J}.
$$
The square root is at least $J$ and $-\log(1-v)\le v/(1-v)$ for $0\le v<1$. In particular $V\le0$ on $y=.5$.

Choose any $0\le\delta\le1.2\cdot10^{-7}$ and work in $x>x_0$, $\delta<y<.5$. The harmonic function
$$
 h(w)=1.0001\,\frac{\delta^2}{2}\Re(w^{-2})
$$
is positive for $\delta>0$ and dominates $V$ on $y=\delta$ because $(1-u)/(1+u)^2\ge1-3u$ for $u=\delta^2/x^2$. The left edge still requires a correction. With $H=.5-\delta$, $\theta=\pi(y-\delta)/H$, $t=e^{-\pi(x-x_0)/H}$, the harmonic extension of $g(v)=\min(v,.5-v)^2/(2x_0^2)$ from the left with zero data on the horizontal sides is
$$
 G(w)=\frac2H\int_\delta^{.5} g(v) \sum_{k=1}^\infty
 t^k\sin(k\theta)\sin\left(\frac{k\pi(v-\delta)}H\right)\,dv .
$$
This is the sine-series Poisson integral, or the disk Poisson integral of the odd periodic extension in polar coordinates. Its kernel is nonnegative by summing the cosines of the difference and sum of the angles. Thus $V\le h+G$ by the maximum principle. At the two left corners the upper limits of $V-h$ are nonpositive and $G\ge0$, and $V$ tends uniformly to $-\infty$ at infinity for fixed $N,m$.

For $x\ge6.499$ we have $t<4\cdot10^{-7}$. The inequalities $|\sin(k\theta)|\le k\sin\theta$ and $\sin\theta\le\pi(y-\delta)/H$ yield
$$
 G(w)\le .0068\,(y-\delta)e^{-2\pi(x-x_0)}. \tag{2}
$$
Indeed, the coefficient is bounded above by
$$
 \frac{\pi}{H x_0^2}\frac{1+t}{(1-t)^3}
 \int_0^1 \min(\delta+Hu,H(1-u))^2\sin(\pi u)\,du
 \le\frac{\pi}{.4999998\,x_0^2}\frac{1+t}{(1-t)^3}
 \left(\tfrac12(1/\pi^2-2/\pi^3)+2\cdot10^{-7}\right)<.0068 .
$$

## Evaluation and passage to periodic sums

By conjugation use the positive arc. Set $d=1-\Im z$, $R=a^2+d^2$ and $w=1/(z-i)$, so $x=a/R$ and $y=d/R$. Since $1-\tanh(\pi Y/2)=2/(e^{\pi Y}+1)$, throughout (1) we have
$$
 1.9999e^{-\pi Y}<d<2.0001e^{-\pi Y},\qquad
 |aY-1|<10^{-8},\qquad |x-Y|<10^{-5},\qquad 0<y<1.2\cdot10^{-7}.
$$
For the last two estimates use $x=a^{-1}/(1+(d/a)^2)$ and the decrease of $Y^2e^{-\pi Y}$.

Now choose $\delta=.9 y$ separately for each evaluation point. Put $B=y^2/(2x^2)=d^2/(2a^2)>1.99 E(Y)$. We have $h(w)\le.810081 B$. From (2),
$$
 G(w)/B\le .00136 e^{-2\pi(x-x_0)} x^2/y
 \le \frac{.00136}{1.9999}e^{\pi(2x_0+.00002-6.5)}<.179 ,
$$
since $x^2/y\le1/d$. Also $\log(|w|/x)=\tfrac12\log(1+2B)\ge.9999B$. Therefore
$$
 a^m |S(z)|\le 3MN \exp(-.02m E(Y)).
$$
The use of the movable edge matters because the left-edge correction is linear in $y-\delta$, whereas its cost at the evaluation point is quadratic in $\delta$.

Finally [the lead argument on uniformity](../lead/exponent/arc.md#uniformity-over-finite-subsets) gives $M\le\exp(.001m E(U))$ for every finite subset once $n$ is sufficiently large. Indeed $e^{.001 E(U)}(2/\pi-.0001 E(U))>2/\pi+.0005 E(U)$ so the same fixed-gap exclusion applies. Pass to growing periodic boxes and subtract the diagonal at cost at most $.16^m$. As $E(Y)\ge E(U)>0$, absorbing constants gives (1).

## Finite weighted version

The same conclusion (1) holds when $f$ is the finite weighted off-diagonal sum of the [lead theorem](../lead/exponent/README.md#1-normalization), with nonnegative unit weights and the same normalization. Indeed the [operator norm estimate](packets.md#operator-norm-without-partitioning-the-weights) permits $S$ to be any unit quadratic form of the full complex Gaussian matrix with the $N$ in the denominator of $V$ replaced by one. The real estimate follows by absolute values. Uniformity of $M$ uses only the gap and subtracting the diagonal costs $a^m$. No passage to periodic boxes is needed.

The scalar inequalities in these two notes can be replayed with `venv/bin/python sprint/a13/check.py` from the repository root.
