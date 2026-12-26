# Using the packet estimate on a slit

This argument replaces the interpolation and Poisson profile of [the first estimate](packing.md). It adapts the crossing-pair method of [Peng–Wu](../../papers/pengwu-sprint.txt) and the packet estimate of [Tanaka](../../papers/tanaka-sprint.txt). The change in the contour is essential. On the midline of the crossing strip $|Z|=1$, and the available exponent is of order $e^{-\pi Y}$. We permit the tilt to have two branch cuts along that very line. Both banks contribute to the contour estimates.

## Theorem

Use the normalized crossing pairs and notation $D,Z,P,p=2/\pi,T=\pi/2$ of Peng–Wu §§1–4, so $R(t)=t^m f(t)=G(1/t)-t^m$ has supremum 1, the positive Laplace transform $f$ has gap $q$, and the positive measure $\nu$ has Laplace transform $G$, with kernel $e^{-mtx}$. Fix $Y_0\ge3.7$ and put
$$
 c=.318,\qquad A=\cosh(\pi Y_0),\qquad b=\frac{\pi c}{2A^2},\qquad d=2b.
$$
Assume along a sequence $m\to\infty$ the following estimate, uniformly in $Y$:
$$
 |Z(1/2+iY)-i|^m\,|f(Z(1/2+iY))|\le e^{o(m)}
 \qquad(Y\ge Y_0). \tag{1}
$$
Then eventually $q<p(1-.99 b)$.

In particular, given the [two-direction packet estimate](../a04/packets.md) at $D_{\rm pkt}=3.96$, taking $Y_0=4.023$ gives
$$
 \liminf_{n\to\infty} -\frac{\log_2\Delta_n}{n}\ge
 \tfrac12\log_2(2\pi/e)+1.5\cdot10^{-11}.
$$
With only the elementary [two-copy packet bound](../lead/exponent/arc.md) at $2+\sqrt5$ and [dyadic weights](../a04/weighted.md), $Y_0=4.295$ gives a gain of $2.71\cdot10^{-12}$. Both conclusions also yield real Gaussian quadratic form inequalities. The proof uses Peng–Wu Proposition 2 and the elementary and unperturbed bounds in [Astra 12](../a12/descent.md).

## The unit circle

For $Y\ge Y_0$ set $t=e^{-\pi Y}$, $u=-1/2+iY$, $z=Z(1+u)=(1+1/u)\tan(Tu)$. Then $|z|=1$ by reflection $Z(1-w)=1/Z(w)$. In fact $\tan(Tu)=i(1+it)/(1-it)$, so
$$
 \frac1{z-i}=x+i/2,\qquad x=\frac{Y+t/2}{1-2Yt}>Y,
 \qquad \frac{\Im z}{\Re z}=x-\frac1{4x}.
$$
Thus the packet bound at ratio $D_{\rm pkt}$ gives (1) whenever $Y_0-1/(4Y_0)\ge D_{\rm pkt}$. Here $|z-i|=\sqrt{2(1-\Im z)}<1$.

We need the explicit margin
$$
 \Re D(1/2+iY)-\log|z-i|\le-.6361 t. \tag{2}
$$
Indeed $D'(1+u)+1/u=\pi(1+u)/\sin(\pi u)$, whence
$$
 \frac{d}{dY}\big[\Re D(1+u)+\log |u|\big]
 =\frac{2\pi Y t}{1+t^2}.
$$
The bracket tends to zero as $Y\to\infty$ since $D'$ tends uniformly to zero at vertical infinity and $\Re D(1+iY)=\log(\tanh(TY)/Y)$. Also $|u(z-i)|=(1-2Yt)/\sqrt{1+t^2}$. Integration bounds the left side in (2) by
$$
 -\frac{(2Y+2/\pi)t}{1+t^2}+\frac{t^2}{2}+2Yt+
 \frac{2Y^2t^2}{1-2Yt}\le-.6361t
$$
using $-\log(1-v)\le v+v^2/(2(1-v))$ and the decrease of $Y^j e^{-\pi Y}$ for $0\le j\le2$ here.

## The analytic tilt

Cut $-d\le\Re w\le1$ along $\Re w=1/2$, $|\Im w|\ge Y_0$. With $v=\sin(\pi w)$ and the principal square root, let
$$
 U(w)=\frac{c}{A}\,\frac{v/A}{1+\sqrt{1-(v/A)^2}},\quad
 h(w)=U(w)-.002 b(w+d)-6 b^2\frac{w+d}{.1\sqrt b+w+d},\quad F=D+h .
$$
Here $A>54000$ and $0<b<2\cdot10^{-10}$. The indicated slits are precisely where the argument of the square root is real nonpositive, since $v$ is non-real away from the real axis and the midline. We have $|U|\le c/A<6\cdot10^{-6}$ by $|1-r|\le|1+r|$ for the square root $r$. Moreover $\Re U$ has the sign of $\Re v$ by the identity $v/A=2j/(1+j^2)$ with $j=AU/c$. Hence $\Re U=0$ on $\Re w=0,1$, and $\Re U\le0$ on $\Re w=-d$.

On **both banks** of each slit,
$$
 \Re U(1/2\pm iY)=\frac c{\cosh(\pi Y)}\le .636t.
$$
This follows immediately by rationalizing the denominator. The identity
$$
 H(w):=W(w)e^{m(D(1-w)+h(w))}f(Z(1-w))
 =W(w)\big[e^{mF(w)}G(Z(w))-e^{m(D(1-w)+h(w))}\big],
 \qquad W(w)=e^{w^2},
$$
holds throughout the cut strip by Peng–Wu (14). Thus by (1), (2) and conjugation, on both banks
$$
 |H(w)|\le |W(w)|e^{-.001bm+o(m)}. \tag{3}
$$
The linear term supplies this uniform margin even as $Y\to\infty$.

For later use,
$$
 U(0)=0,\qquad U'(0)=b,\qquad U'(w)=b\frac{2\cos(\pi w)}{r(1+r)}.
$$
Consequently $|U'|\le1.00001 b$ on the real segment and $|U''|\le40b$ on $|\Im w|\le1$. For the latter, $|v|,|\cos(\pi w)|\le12$, $|r-1|\le144/A^2$ and $|r'|\le144\pi/(.999 A^2)$. The rational term in $h$ has first and second derivatives bounded by $60 b^{3/2}$ and $1200 b$ on the strip, with second derivative $\le b$ if $\Re w\ge.5$. In particular
$$
 |h'(s)|\le1.01 b\qquad(-d\le s\le1),\qquad
 h'(s)\ge .997 b\qquad(-d\le s\le0).
$$
