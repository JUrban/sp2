# A positive dilation average through the turning point

Use the notation of [Peng and Wu, §§3–5](https://zenodo.org/records/25408059) (PW), including $p=2/\pi$, $T=1/p$, $W(w)=e^{w^2}$ and
$$
 K_m(t)=\int_{\Re w=1} W(w)e^{m(D(w)-tZ(w))}\,\frac{dw}{2\pi i}.
$$
We will average the kernels $C^{-m} K_m(x/C)$ against $dC/C$ on $[1,2]$. This permits a single estimate in place of the successive dilations of PW §5.

**Lemma.** For $m\ge10^{100}$ and $p\le x\le1$,
$$
 J(x):=\int_0^x(et)^m K_m(t)\,\frac{dt}t\ \ge\ \frac{.01}m,
 \qquad J(x)-J(x/2)\ge\frac{.009}m .
 \tag{1}
$$

## A sine integral

For any $\delta\ge0$, $b>0$, and any bounded interval $L\subseteq[0,\infty)$,
$$
 \int_L \sin(\delta y-b y^3)\,\frac{dy}y\ge-1.555 .
 \tag{2}
$$
In the case $\delta>0$ scale $y$ by the location of the positive stationary point. The phase becomes $\phi(u)=A(3u-u^3)/2$ for some $A>0$. On $u\ge\sqrt3$ put $v=-\phi(u)$. The resulting weight $du/u=dv/(u v')$ is decreasing in $v$, and
$$
 u v'=3v+3Au\ge\max\{3v,3\sqrt3 A\}.
$$
The integral there is at least $-\min\{\pi/3,2/(3\sqrt3 A)\}$. Indeed the integral of $\sin v$ against a positive decreasing weight on any interval is at most that on the first positive half-wave $[0,\pi]$, by pairing successive half-waves. For $\delta=0$, use $v=b y^3$ and the same $-\pi/3$ bound. This also proves (2) when $0<A\le\pi$, since the phase on $[0,\sqrt3]$ then belongs to $[0,\pi]$.

Assume $A>\pi$. The part on $[1,\sqrt3]$ costs at most $\log\sqrt3$. On $[0,1]$ use
$$
 \frac{du}u=\frac{d\phi}\phi-d\log(1-u^2/3).
$$
The second term costs at most $\log(3/2)$. The first has integral against $\sin\phi$ bounded below by
$$
 -\int_\pi^{2\pi}\frac{|\sin v|}v\,dv\ge -\frac{3}{2\pi},
$$
using half-wave pairing again and bounding $1/v$ by its chord. The total possible cost is at most
$$
 \frac2{3\sqrt3\pi}+\log\sqrt3+\log(3/2)+\frac3{2\pi}<1.555.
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

### Heights up to $L/\sqrt m$, where $L=10^6$

Put $s=y\sqrt m$, $v=(h-1)\sqrt m$ and $V=(X-1)\sqrt m\ge0$. This part of (3) differs by less than $.0001$ from
$$
 \Re\int_0^L\int_{-\infty}^V e^{-v^2/2-isv}\,dv\,ds
 =\int_{-\infty}^V e^{-v^2/2}\frac{\sin(Lv)}v\,dv.
$$
Indeed the replacement in (4) costs at most $20L m^{-1/4}$, replacing the upper endpoint by $V$ costs at most $2L^3/\sqrt m$ since $1-y^2\le a(y)\le1$, and the remaining exponential differs from $1$ by at most $10L^3/\sqrt m$ since $|B(y)-y|\le2y^3$ here. The latter error after integration is at most $30L^4/\sqrt m$. The two elementary estimates follow from $\tanh t\ge t-t^3/3$ and the series of $\sinh$.

The part up to zero equals $\sqrt{\pi/2}\int_0^L e^{-s^2/2}ds>\pi/2-.0001$ by Gaussian Fourier inversion. The part from zero to $V$ is nonnegative by pairing successive half-waves against a decreasing positive weight.

### Remaining heights

Two integrations by parts in $h$, writing $H=Xa(y)$, give
$$
 m\int_0^H F(h)e^{-imyh}\,dh=\frac{i}y F(H)e^{-imyH}+R,
 \qquad |R|\le\frac{20}{\sqrt m\,y^2}.
$$
Indeed $F,F'$ vanish at zero, $F'=((m-1)/h-m)F$ and $F''$ changes sign at $(m-1\pm\sqrt{m-1})/m\in(1/2,2)$. At these two extrema $|F'|\le4\sqrt m$, so the total variation of $F'$ is at most $16\sqrt m$. Thus $R$ costs at most $20/L$. The remaining real integral is
$$
 \int_{L/\sqrt m}^\infty e^{-y^2}F(H)\sin\big(m(yH-B(y))-2y\big)\,\frac{dy}y .
 \tag{5}
$$
For $y\ge2$, $H\le1/2$ and $F(H)\le 2e^{-mI(1/2)}$. On $Y\le y\le2$, with $Y=m^{-11/50}$, we have $H\ge a(2)>1/4$ and
$$
 -y H'/H=1-d(y)\ge\frac{\pi^2 y^2}{6+\pi^2y^2}\ge y^2/5 .
$$
Hence the absolute cost on this interval is at most $20Y^{-2}\int_0^\infty F(h)dh\le60m^{-3/50}$. The entire cost above $Y$ is less than $.0001$.

On $0\le y\le Y$, set $\chi=T^2/3$. Taylor expansion gives
$$
 \left|yH-B(y)-\left((X-1)y-\chi(X-2/3)y^3\right)\right|\le200y^5 .
$$
For example $a$ and $d$ are even and of modulus at most $3$ on $|z|=1/2$, using $|\cosh(Tz)|\ge\cos(T/2)$ and $|\sinh(\pi z)|\ge2|z|$. Their quadratic Taylor polynomials are $1-\chi y^2$ and $1-2\chi y^2$. The Cauchy bound on each remainder is $3(2y)^4/(1-4y^2)$, and $B'=d$. As $F(H)$ is unimodal of maximum at most $(1-1/m)^{-1}\le1+2/m$, replacing the phase in (5) by the displayed cubic times $m$ and dropping $e^{-y^2}$ costs at most
$$
 2(Y^2/2+2Y+40mY^5)<.0001 .
$$
The resulting integral is at least $-1.555(1+2/m)$ by (2).

Combining the estimates, $\pi m J(x)/e>\pi/2-1.555-.001$, proving the first assertion. For $t\le1/2$ the right-edge formula gives $|(et)^m K_m(t)|\le e^{-mI(tT)}$ since $A(y)\le T$ and $\int |W(1+iy)|dy/(2\pi)<1$. Thus
$$
 |J(x/2)|\le e^{-(m-1)I(T/2)}\int_0^\infty e^{-I(u)}\,\frac{du}u
 <.001/m.
$$
This finishes (1).
