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

## The displaced edge

Suppose $q\ge q_0=p(1-.99 b)$. Let $a_t(y)=\Re Z(1+t+iy)$ and $J_t(y)=\Re D(1+t+iy)-\log a_t(y)$ for $0\le t\le d$. We show
$$
 J_d(y)\le2.00002 b^2. \tag{4}
$$
From Peng–Wu §13.1, $J_0=\partial_t J_0=0$ identically. On this edge the second normal derivative equals the Laplacian, so
$$
 \partial_t^2 J_0=\frac{|Z'(1+iy)|^2}{a_0^2}
 =\frac{u^2}{y^2}+(1-u)^2\le1,
 \qquad u=1-\frac{\pi y}{\sinh(\pi y)} .
$$
Here $Z(1+iy)=(1+iy)a_0(y)$, $a_0=\tanh(Ty)/y$ and $0\le u\le2y^2/(1+y^2)$. The upper bound for $|y|<1$ follows by comparing $\sinh(\pi y)/(\pi y)$ termwise with $(1+y^2)/(1-y^2)$. All expressions at zero are continuous limits.

For clarity, we use the elementary estimates $|Z'|\le8$, $|Z''|\le38$, $|Z'''|\le300$, $|D'''|\le88$ on $-.1\le\Re w\le1.1$ from [Astra 12](../a12/descent.md). On $|y|\le2$ we have $a_t>.48$ since $a_0\ge\tanh(\pi)/2$. For $y\ge2$ write $Z(1+u)=(1+1/u)\tan(Tu)$ on the circle $|u-(t+iy)|=.4$. There $|1/u|\le1.25/y$ and $|\tan(Tu)-i|\le3e^{-\pi(y-.4)}$, so $|Z(1+u)-i|\le2/y$. Cauchy's estimate gives $|Z'|\le5/y$ at the center, hence $a_t\ge.98/y$ by integration from zero displacement. This also proves positivity of $\Re Z$ on the whole enlarged strip by reflection and the unperturbed signs. The inverse real parts grow at most polynomially there by the same tangent formula at vertical infinity. Applying Cauchy's estimates through third order and combining the two ranges gives
$$
 |Z'|/a_t\le17,\qquad |Z''|/a_t\le80,\qquad |Z'''|/a_t\le625
$$
on the displaced band. Thus $|\partial_t^3 J_t|\le88+625+3\cdot17\cdot80+2\cdot17^3<15000$. This proves (4).

On $w=-d+iy$ the rational term of $h$ has real part $-6 b^2 y^2/(.01 b+y^2)$ and the linear term has zero real part. For $|y|\ge.3\sqrt b$ use $\Re U\le0$ and the trivial bound $a^m|f(a+ic')|\le1$ to bound the exponent of $|H/W|$ per $m$ by $J_d-5.4 b^2$. For $|y|\le .3\sqrt b$ integration of $U'$ from the imaginary axis gives
$$
 \Re U(-d+iy)\le -1.999 b^2
$$
because $|U'(s+iy)-b|\le40b(d+.3\sqrt b)$ on this horizontal segment. The real gap bound of Peng–Wu (9) gives
$$
 a_d(y)^m|f(Z(1+d+iy))|\le e^{-m I_+(q_0a_d(y))},
$$
where $I_+(v)=v-1-\log v$ for $v>1$ and zero otherwise. Taylor expansion first horizontally from $Z(1)=Z'(1)=T$, then vertically, with $|Z''|\le38$ gives $q_0a_d(y)\ge1+1.009 b-13y^2$. Convexity at $1+1.009 b$ yields $I_+(q_0 a_d(y))\ge .508 b^2-14 b y^2$ since $I_+(1+x)\ge x^2/(2(1+x))$ for $x>0$. The rational term contributes at most $-60 b y^2$. Combining both ranges proves
$$
 |H(-d+iy)|\le |W(-d+iy)|e^{mC},\qquad C=-.506 b^2. \tag{5}
$$
