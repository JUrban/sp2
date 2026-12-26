# A positive dilation average through the turning point

Use the notation of [Peng and Wu, §§3–5](https://zenodo.org/records/25408059) (PW), including $p=2/\pi$, $T=1/p$, $W(w)=e^{w^2}$ and
$$
 K_m(t)=\int_{\Re w=1} W(w)e^{m(D(w)-tZ(w))}\,\frac{dw}{2\pi i}.
$$
We will average the kernels $C^{-m} K_m(x/C)$ against $dC/C$ on $[1,2]$. This permits a single estimate in place of the successive dilations of PW §5.

**Lemma.** For $m\ge10^{24}$ and $p\le x\le1$,
$$
 J(x):=\int_0^x(et)^m K_m(t)\,\frac{dt}t\ \ge\ \frac{.01}m,
 \qquad J(x)-J(x/2)\ge\frac{.009}m .
 \tag{1}
$$

## A sine integral

For any $\delta\ge0$, $b>0$, and any bounded interval $L\subseteq[0,\infty)$,
$$
 \int_L \sin(\delta y-b y^3)\,\frac{dy}y\ge-1.45 .
 \tag{2}
$$
In the case $\delta>0$ scale $y$ by the location of the positive stationary point. The phase becomes $\phi(u)=A(3u-u^3)/2$ for some $A>0$. On $u\ge\sqrt3$ put $v=-\phi(u)$. The resulting weight $du/u=dv/(u v')$ is decreasing in $v$, and
$$
 u v'=3v+3Au\ge\max\{3v,3\sqrt3 A\}.
$$
The integral there is at least $-\min\{\pi/3,2/(3\sqrt3 A)\}$. Indeed the integral of $\sin v$ against a positive decreasing weight on any interval is at most that on the first positive half-wave $[0,\pi]$, by pairing successive half-waves. For $\delta=0$, use $v=b y^3$ and the same $-\pi/3$ bound. This also proves (2) when $0<A\le\pi$, since the phase on $[0,\sqrt3]$ then belongs to $[0,\pi]$.

Assume $A>\pi$. On $[0,1]$ use
$$
 \frac{du}u=\frac{d\phi}\phi-d\log(1-u^2/3).
$$
The second term costs at most $\log(3/2)$. The first has integral against $\sin\phi$ bounded below by
$$
 -\int_\pi^{2\pi}\frac{|\sin v|}v\,dv\ge -\frac{3}{2\pi},
$$
using half-wave pairing again and bounding $1/v$ by its chord. Together these two costs are below $.884$.

It remains to include $[1,\sqrt3]$ and the earlier tail. When $\pi<A\le2\pi$, we have $0\le\phi(u)\le\pi$ on $[1.54,\sqrt3]$, so the extra cost is at most $\log(1.54)+2/(3\sqrt3\pi)<.56$. For $A\ge2\pi$ split at $c=1.3$. Up to $c$ pay $\log c$. On $[c,\sqrt3]$ change variables to $-\phi(u)$, with decreasing weight $2/(3Au(u^2-1))$. This part costs at most twice the initial weight by integration against the sine. Thus the extra cost including the tail is at most
$$
 \log c+\frac{2}{3\pi c(c^2-1)}+\frac1{3\sqrt3\pi}<.562.
$$
This proves (2). By integrating over superlevel sets, the same lower bound times $M$ holds after multiplication by any nonnegative unimodal weight of height at most $M$ on $L$.

## The average

Write $A(y)=\tanh(Ty)/y$, $a(y)=A(y)/T$, $B(y)=\Im D(1+iy)$, and $X=x/p\in[1,T]$. Continuous values are understood at zero. From $Z(1+iy)=(1+iy)A(y)$ and $D'=(w/Z)Z'$,
$$
 B'(y)=1+y a'(y)/a(y)=\frac{\pi y}{\sinh\pi y}=:d(y).
$$
Set $F(h)=e^{-mI(h)}/h$ with $I(h)=h-1-\log h$. By the right-edge identity $\Re D(1+iy)=\log A(y)$ and the substitution $h=t A(y)$,
$$
 \frac{\pi m}e J(x)
 =\Re\int_0^\infty e^{-y^2+i(2y+mB(y))}
 \left(m\int_0^{X a(y)}F(h)e^{-imyh}\,dh\right)dy .
 \tag{3}
$$
The substitution also proves absolute integrability before interchanging these two integrations. For later use, with $F$ extended by zero to $h\le0$,
$$
 \int_{\mathbb R}\left|F(1+v/\sqrt m)-e^{-v^2/2}\right|dv\le20 m^{-1/4},
 \qquad \int_0^\infty F(h)dh\le3/\sqrt m.
 \tag{4}
$$
Indeed, for $|v|\le m^{1/12}$ the logarithms differ by at most $4m^{-1/4}$ from the log series. Outside, $I(h)\ge m^{-5/6}/4$ by monotonicity on either side of $1$ and $I(1\pm s)\ge s^2/4$ for $0\le s\le1/2$. Integrate the remaining factor $e^{-I(h)}/h=e^{1-h}$ to bound that tail by $e\sqrt m\exp(-(m-1)m^{-5/6}/4)$. The Gaussian tail is at most $2m^{-1/12}\exp(-m^{1/6}/2)$.

### Heights up to $L/\sqrt m$, where $L=200$

Put $s=y\sqrt m$, $v=(h-1)\sqrt m$ and $V=(X-1)\sqrt m\ge0$. This part of (3) differs by less than $.008$ from
$$
 \Re\int_0^L\int_{-\infty}^V e^{-v^2/2-isv}\,dv\,ds
 =\int_{-\infty}^V e^{-v^2/2}\frac{\sin(Lv)}v\,dv.
$$
Indeed the replacement in (4) costs at most $20L m^{-1/4}$, replacing the upper endpoint by $V$ costs at most $2L^3/\sqrt m$ since $1-y^2\le a(y)\le1$, and the remaining exponential differs from $1$ by at most $s^2/m+(2s+2s^3)/\sqrt m$ since $|B(y)-y|\le2y^3$ here. The latter error after integration is at most $2L^4/\sqrt m$. The two elementary estimates follow from $\tanh t\ge t-t^3/3$ and the series of $\sinh$.

The part up to zero equals $\sqrt{\pi/2}\int_0^L e^{-s^2/2}ds>\pi/2-.0001$ by Gaussian Fourier inversion. The part from zero to $V$ is nonnegative by pairing successive half-waves against a decreasing positive weight.

### Remaining heights

Two integrations by parts in $h$, writing $H=Xa(y)$, give
$$
 m\int_0^H F(h)e^{-imyh}\,dh=\frac{i}y F(H)e^{-imyH}+R,
 \qquad |R|\le\frac{6}{\sqrt m\,y^2}.
$$
Indeed $F,F'$ vanish at zero, $F'=((m-1)/h-m)F$ and $F''$ changes sign at $(m-1\pm\sqrt{m-1})/m\in(1/2,2)$. At these two extrema $|F'|=\sqrt{m-1}e^{-mI(h)}/h^2\le1.01\sqrt m$, so the total variation of $F'$ is at most $4.04\sqrt m$. Thus $R$ costs at most $6/L=.03$. The remaining real integral is
$$
 \int_{L/\sqrt m}^\infty e^{-y^2}F(H)\sin\big(m(yH-B(y))-2y\big)\,\frac{dy}y .
 \tag{5}
$$
For $y\ge2$, $H\le1/2$ and $F(H)\le 2e^{-mI(1/2)}$. On $.1\le y\le2$, we have $H\ge a(2)>1/4$ and
$$
 -y H'/H=1-d(y)\ge\frac{\pi^2 y^2}{6+\pi^2y^2}\ge y^2/5 .
$$
Hence the absolute cost on this interval is at most $2000\int_0^\infty F(h)dh\le6000/\sqrt m$. The entire cost above $.1$ is less than $.0001$.

For $Y=m^{-1/4}\le y\le.1$, put $\theta=yH-B(y)$. Then
$$
 \theta'=(H-1)d(y),\qquad \theta''=H'd+(H-1)d'\le-y .
$$
Indeed $H\ge1-y^2\ge.99$, $d\ge.98$, $1-d\ge1.6y^2$ and $0\le-d'\le4y$. The bounds on $d$ follow from the series of $\sinh$ and the preceding lower bound for $1-d$. For the derivative use $z\coth z-1\le z^2/3$ by integrating $t\sinh t\le t^2\sinh(z)/z$ up to $z=\pi y$. It follows that $-H'\ge.99\cdot1.6y$.

On any subinterval the integral of $\exp(i(m\theta-2y))$ has modulus at most $8/\sqrt{mY}$. The region with $|m\theta'-2|\le\sqrt{mY}$ has length at most $2/\sqrt{mY}$ and on either remaining interval the monotone derivative bound gives $2/\sqrt{mY}$ by integration by parts. The weight $e^{-y^2}/y$ is decreasing and $F(H)$ is unimodal of maximum at most $(1-1/m)^{-1}\le1+2/m$. Integrate over superlevel sets of both weights, whose intersections are intervals. This part of (5) costs at most $9/\sqrt{mY^3}\le.009$.

On $0\le y\le Y$, set $\chi=T^2/3$. Taylor expansion gives
$$
 \left|yH-B(y)-\left((X-1)y-\chi(X-2/3)y^3\right)\right|\le200y^5 .
$$
For example $a$ and $d$ are even and of modulus at most $3$ on $|z|=1/2$, using $|\cosh(Tz)|\ge\cos(T/2)$ and $|\sinh(\pi z)|\ge2|z|$. Their quadratic Taylor polynomials are $1-\chi y^2$ and $1-2\chi y^2$. The Cauchy bound on each remainder is $3(2y)^4/(1-4y^2)$, and $B'=d$. On $[L/\sqrt m,Y]$, replacing the phase in (5) by the displayed cubic times $m$ and dropping $e^{-y^2}$ costs at most
$$
 2(Y^2/2+2Y+40mY^5)<.0001 .
$$
The resulting integral is at least $-1.45(1+2/m)$ by (2).

Combining the estimates, $\pi m J(x)/e>\pi/2-1.45-.05$, proving the first assertion. For $t\le1/2$ the right-edge formula gives $|(et)^m K_m(t)|\le e^{-mI(tT)}$ since $A(y)\le T$ and $\int |W(1+iy)|dy/(2\pi)<1$. Thus
$$
 |J(x/2)|\le e^{-(m-1)I(T/2)}\int_0^\infty e^{-I(u)}\,\frac{du}u
 <.001/m.
$$
This finishes (1).
