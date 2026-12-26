# A uniform sign including the turning point

Use $Z,D,P,p,T$ and $K_m$ as in Peng–Wu §§3–4. For $0\le x\le p$, let $P(s_x)=x$ with $0\le s_x\le1$, and put $B(x)=xZ(s_x)-D(s_x)$.

**Lemma.** For $m\ge10^{24}$,
$$
 K_m(x)\ge .001 m^{-1/2} e^{-mB(x)}\qquad (0\le x\le p).
$$
Near the degeneracy we move the integration line a little farther left than the real saddle, stopping at distance at least $m^{-1/3}$ from the right edge. A cubic phase remains after rescaling, with a Gaussian-weighted mean cosine bounded away from zero.

## Strip bounds

We use the elementary estimates in [the vertical descent proof](../a12/descent.md), through the unperturbed drop. On $0\le\Re w\le1$,
$$
 |Z|\le3,\quad |Z'|\le8,\quad |Z''|\le38,\quad |Z'''|\le300,\quad
 |D'|\le7,\quad |D''|\le18,\quad |D'''|\le88.
$$
Write $F=D-xZ$. The same radius $.4$ Cauchy estimate from $|D'|\le7$, $|Z|\le3$ on $-1/2\le\Re w\le3/2$ gives $|F^{(4)}|\le4000$. We also have $Z'>0$ on $[0,1]$ and, for $0\le s\le1$,
$$
 (D-P(s)Z)(s)-\Re(D-P(s)Z)(s+iy)\ge\frac{1-s}{1000}\min(y^2,1).
 \tag{1}
$$
In addition
$$
 0\le p-P(1-v)\le\chi v^2,\qquad \chi=T^2/3<.823,\qquad 0\le v\le1 .
 \tag{2}
$$
Indeed $P(1-v)=v\cot(Tv)$ and with $t=Tv$, $\sin t-t\cos t=\int_0^t r\sin r\,dr\le t^3/3$, $\sin t\ge t/T$.

## Choice of line

Let $\lambda=\max(1-s_x,m^{-1/3})$, $s=1-\lambda$ and $h=(m\lambda)^{-1/2}$. Then $0\le x-P(s)\le\chi\lambda^2$ and this difference is zero unless $\lambda=m^{-1/3}$. By (1),
$$
 F(s)-\Re F(s+iy)\ge\frac{\lambda}{2000}\min(y^2,1).
 \tag{3}
$$
In fact the perturbation costs at most $(x-P(s))\min(19y^2,6)$ by the second derivative bound and reality of $Z'$ on the real axis. For $|y|\le.001$ we will use the stronger estimate
$$
 F(s)-\Re F(s+iy)\ge .1\lambda y^2 .
 \tag{3a}
$$
In fact the same unperturbed proof of (1) gives a derivative in $y$ of the drop at least $\Im P(s+iy)\Re Z'(s+iy)$ for $0<y\le.001$, with $\Im P(s+iy)\ge .4\lambda y$ and $Z'(s)\ge p$. Hence $\Re Z'(s+iy)\ge p-.038>.59$. Integrating and applying the same perturbation estimate proves (3a), as $m^{-1/3}\le10^{-8}$.

Moreover $F(s)\ge F(s_x)=-B(x)$, since $F'=(P-x)Z'\le0$ on $[s,s_x]$.

Shift the contour of $K_m(x)$ to $s$, permissible by the strip bounds, the right-edge identity $\Re D(1+iy)=\log A(y)$ of PW (17) and the Gaussian window. After $y=hu$ divide the result by $h\exp(s^2+mF(s))/(2\pi)$. The resulting real integral differs by less than $.001$ from
$$
 \int_{\mathbb R}e^{-a u^2}\cos(bu+cu^3)\,du,\qquad
 a=\frac{F''(s)}{2\lambda},\quad b=\sqrt{m/\lambda}\,F'(s),\quad
 c=\frac{-F'''(s)}{6\sqrt{m\lambda^3}} .
 \tag{4}
$$
Indeed $a\ge.1$ by (3a). For $|hu|\le.001$ both complex exponentials are bounded in modulus by $e^{-.1u^2}$. The difference of their exponents is bounded in absolute value by
$$
 2h|u|+h^2u^2+4000 m h^4 u^4/24\le m^{-1/3}(2|u|+u^2+167u^4),
$$
since $h,m h^4\le m^{-1/3}$. Integrating the exponential derivative along the line segment between the exponents and using Gaussian moments, the cost is at most
$$
 m^{-1/3}\int_{\mathbb R}(2|u|+u^2+167u^4)e^{-.1u^2}\,du<80000 m^{-1/3}\le.0008 .
$$
For $|u|>.001/h$ the integral in (4) has absolute tail less than $.0001$, and the exact tail costs at most $\sqrt\pi h^{-1}\exp(-10^{-6}m\lambda/2000)<.0001$ by (3) and the window, using $m\lambda\ge m^{2/3}$.

## Controlling the cosine

Since $P'(1)=0$, $P''(1)=-2T/3$ and $Z'(1)=T$,
$$
 |F''(1)|\le38\chi\lambda^2,\qquad
 |F'''(1)+2\chi|\le300\chi\lambda^2.
$$
Thus $a\le220$ by $|F'''|\le388$. If $\lambda\le10^{-5}$ then $|F'''(t)+2\chi|\le4000\lambda+300\chi\lambda^2$ for $s\le t\le1$. Integrating once gives $.80\le a\le.85$, and $0\le c\le.29$. Also $-1.31\le b\le0$ since $b$ vanishes unless $m\lambda^3=1$, and then $|b|\le\chi Z'(s)\le\chi(T+38\lambda)$.

If $\lambda>10^{-5}$ then $b=0$ and $|c|\le 65/\sqrt{m\lambda^3}<.003$. In both ranges $bc\le0$, so $\cos t\ge1-t^2/2$ and Gaussian moments bound (4) below by
$$
 \sqrt{\pi/a}\left(1-\frac{b^2}{4a}-\frac{15c^2}{16a^3}\right)\ge .3\sqrt{\pi/220}>.03 .
$$
Restoring the prefactor and using $h\ge m^{-1/2}$ proves the lemma.
