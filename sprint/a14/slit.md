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
 |Z'|/a_t\le17,\qquad |Z''|/a_t\le80,\qquad |Z'''|/a_t\le626
$$
on the displaced band. Thus $|\partial_t^3 J_t|\le88+626+3\cdot17\cdot80+2\cdot17^3<15000$. This proves (4).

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

## Low real saddles and the high tail

Take $r_*=3\sqrt b$ and $-d\le s\le1-r_*$. Write
$$
 X(s)=\frac{F'(s)}{Z'(s)}=P(s)+\frac{h'(s)}{Z'(s)},\qquad F_x(w)=F(w)-x Z(w).
$$
For $x=X(s)$, the drop bounds in [Astra 12](../a12/descent.md) apply on the **truncated** line $|y|\le3.5$. Indeed the proof there uses vertical derivatives only for $0\le y\le1$, and pointwise values above height 1. In its notation one can take
$$
 M_0=12\cdot10^{-6},\qquad M_1=1.01 b,\qquad
 M_2=\begin{cases}1240 b,&s<1/2,\\ 41 b,&s\ge1/2.\end{cases}
$$
The linear term has constant real part on each vertical, and the rational term has maximal real part at height zero. The conditions $M_2+76M_1\le (1-s)/1000$ and $M_0+12M_1\le1/40000$ follow from $b<2\cdot10^{-10}$. Therefore
$$
 F_x(s)-\Re F_x(s+iy)\ge\frac{1-s}{2000}\min(y^2,1)\quad(|y|\le3.5),
 \qquad Z'(s)X'(s)=F_x''(s)\ge (1-s)/1000.
$$
Since $Z'(s)>1/2$ by the same elementary estimates, $X$ strictly increases. We have $F'(-d)<0$ by $D'(-d)\le-d+44d^2$ and $F'(0)>0$. Thus $X$ has a unique zero $s_0\in(-d,0)$ and $F$ has its minimum there. By $h(-d)=U(-d)\ge-1.00001 b d$, the derivative lower bound on $h$ and Taylor's formula,
$$
 F(s_0)\ge\tfrac12s_0^2-15d^3-1.00001 b d+.997 b(s_0+d)
 \ge-.504 b^2>C. \tag{6}
$$

Put $x_*=X(1-r_*)$. For $0\le v\le.01$, one has $.5v^2\le p-P(1-v)\le.55v^2$, since for $a=Tv$ the difference is
$\int_0^a t\sin t\,dt/(T\sin a)$ and $.99t\le\sin t\le t$ in this range. At $s=1-r_*$, $Z'(s)>1$ by the second derivative bound, so $|X(s)-P(s)|\le1.01b$. Therefore $p-r_*^2\le x_*<p$. For $x_*\le x\le p$ the unperturbed saddle $\sigma_x=P^{-1}(x)$ has $1-\sigma_x\le2r_*$. By Peng–Wu (25),
$$
 E(x)=\int_x^p\frac{1-\sigma_t}{t}\,dt\le4r_*^3<.0016 b.
$$
On the right $\Re h\le-.002 b$ and $\Re D(1+iy)=\log a_0(y)$. Thus uniformly in $y$,
$$
 \int_{(x_*,\infty)}|e^{mF_x(1+iy)}|\,d\nu(x)
 \le e^{-.0004bm+o(m)}. \tag{7}
$$
Indeed $a_0^m e^{-mxa_0}\le(ex)^{-m}=e^{-mB_{\rm PW}(x)+mE(x)}$ on $[x_*,p]$, where $B_{\rm PW}$ is Peng–Wu (23). Use the same inequality through $(ex)^{-m}$ on $[p,1]$. Now apply Peng–Wu (30) and (31), the latter on $[1,\infty)$. The subtracted term in $H$ divided by $W$ has modulus at most $e^{-.002bm}$ there by $\Re D(-iy)\le0$.

## Contour integrals and reconstruction

All integrations below use the upward orientation on vertical lines and the normalization $dw/(2\pi i)$. For $0\le x\le x_*$ put $s_x=X^{-1}(x)$. To estimate
$$
 K(x)=\frac1{2\pi i}\int_{\Re w=1} W(w)e^{mF_x(w)}\,dw
$$
move **only the part $|\Im w|\le3.5$** to $\Re w=s_x$, joining the endpoints horizontally. This shift stays below the slits in absolute height. Uniformly for $|y|\ge3.5$ on the whole strip we have $\Re D(w)\le-1.15$. Indeed on the right it is at most $-\log(3.5)$, and
$$
 |\Re D'(w)|\le \frac{1+d}{y^2}+\frac{\pi\sqrt{1+y^2}}{\sinh(\pi|y|)}<.084
$$
by $D'=1/(1-w)-\pi w/\sin(\pi w)$. Thus $\Re F_x<-1.14$ there, while $F_x(s_x)>-1.01$ since $F(s_x)\ge F(s_0)$ and $x Z(s_x)\le pT=1$. Consequently horizontal segments and the tails on the right are negligible relative to the saddle value.

The saddle argument of Peng–Wu §§4.2, 15 now yields
$$
 K(x)=\frac{W(s_x)e^{m F_x(s_x)}}{\sqrt{2\pi m F_x''(s_x)}}(1+o(1))
$$
uniformly on this compact interval for fixed $b$. Indeed the drop dominates $(r_*/2000)\min(y^2,1)$, and under $y=t/\sqrt m$ Taylor expansion is uniform on every bounded $t$-interval. The kernel is real by conjugation and the leading coefficient is positive.

In contrast, for $H$ integrate over the entire cut strip. Cauchy's theorem bounds the integral on the right by the absolute integrals on the left and the two banks of both cuts. To justify this, use finite rectangles with thin notches from the top and bottom down to the branch points. First shrink the notches at fixed height and fixed $m$. The boundary values exist and are bounded on each compact bank including the branch point. The closing arcs at the branch points therefore disappear. Then send the rectangle height to infinity. The Gaussian window dominates uniformly for fixed $m$ by the bounds on $\Re h$, $D'$, and the polynomial growth of the inverse real parts of $Z$ and $1/Z$. This argument also applies with a pole on the real axis for Cauchy's formula below. Fubini on the right follows for fixed $m$ from $G(a)\le1+a^{-m}$ and $|e^{mD(1+iy)}|=a_0(y)^m$.

By (3), (5), (7) and the subtracted-term bound, the integral of $K$ against $\nu$ over $[0,x_*]$ is at most $e^{mC+o(m)}$. Removing the uniformly positive saddle prefactor at cost $O(\sqrt m)$ gives
$$
 \int_{[0,x_*]} e^{mF_x(s_x)}\,d\nu(x)\le e^{mC+o(m)}. \tag{8}
$$

For $-b\le u\le3/4$ apply Cauchy's formula with integrand $H(w)/(w-u)$ in the cut strip. The denominator costs only a fixed factor on all the original boundary pieces. For each low energy on the right move the central part of its integral as above to $\Re w=s_x-1/m$ if $s_x<u$ and to $s_x+1/m$ otherwise. Both lines are in the strip for large $m$ since the saddles form a compact subinterval of $(-d,1)$. Their distance to the pole is at least $1/m$. The uniform derivative bound on the compact central rectangle, the drop estimate, and the estimate above height 3.5 bound each shifted integral by $O(m)e^{mF_x(s_x)}$. The choice of shifts is measurable and equality places the pole on the left of the shifted line. The sole residue occurs for $s_x<u$. Thus by (8),
$$
 W(u)e^{mF(u)}R(1/Z(u))=H(u)=W(u)e^{mF(u)}
 \int_{0\le x\le x_*,\ s_x<u}e^{-mx Z(u)}\,d\nu(x)+O(e^{mC+o(m)}).
$$
On the residue range, monotonicity of $Z$ gives
$$
 -xZ(u)-F_x(s_x)=-F(s_x)+x(Z(s_x)-Z(u))\le-F(s_0).
$$
Also $F(u)\ge F(s_0)$. Applying (8) again and using (6) yields
$$
 R(1/Z(u))\le e^{-.002b^2m+o(m)} .
$$
This interval covers $t_2=1/Z(3/4)<1$ through $t_1=1/Z(-b)=Z(1+b)$ with $q_0t_1>1+.009 b$ by Taylor's estimate at 1. For $t\ge t_1$ apply the real gap bound. For $t\le t_2$ use $R(t)\le G(1/t_2)=t_2^m+R(t_2)$. This contradicts the normalization $\sup R=1$ and proves the crossing theorem.

## Finite operators and unrestricted packings

On a fixed finite set $X$ of at least two points separated by $r>0$ maximize
$$
 t^m\sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}
$$
jointly over $t>0$ and nonnegative unit weights $u$. This positive maximum $M_0$ exists since both endpoint limits are zero uniformly in $u$ on the given finite set. Dilate the set by $M_0^{1/(2m)}$, so the maximum becomes 1. For the maximizing weights the off-diagonal sum $f$ defines a normalized crossing pair by Gaussian Fourier inversion, as in [the lead](../lead/exponent/arc.md#uniformity-over-finite-subsets). On this dilated set the Gaussian quadratic form bound with $M=1$ holds for **all** nonnegative weights. We require no comparison of the gaps of different weighted families.

Assume $q=\pi r^2 M_0^{1/m}/m\ge p(1-.99 b)$ in an unbounded sequence of dimensions. We have $q>.6366$. By [Astra 4's packet inequality (3)](../a04/packets.md#variable-widths-and-the-operator-norm) with $\rho=1$, $D_{\rm pkt}=3.96$,
$$
 |z-i|^m |1+f(z)|\le3
$$
on the arc for $Y_0=4.023$. Removing the diagonal costs at most 1, so (1) holds. Alternatively the elementary [two-copy packet argument](../lead/exponent/arc.md) with the [operator norm observation](../a13/packets.md#operator-norm-without-partitioning-the-weights) or [dyadic weights](../a04/weighted.md) gives (1) at $Y_0=4.295$, with no spherical-code prerequisite.

In each case the crossing theorem gives a contradiction. Undoing dilation and taking absolute values of arbitrary real weights yields in all sufficiently large dimensions
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}\le
 \left(\frac{mp(1-.99 b)}{\pi r^2 t}\right)^m\sum_i u_i^2\qquad(t>0).
$$
A singleton satisfies this directly. Passing to growing periodic boxes with equal weights and then taking $t\downarrow0$ as in Peng–Wu §§1 and 8 bounds the center density to the power $1/m$ by $m p(1-.99 b)/(\pi r^2)$. Their packing density formula, Stirling and periodic approximation then give a bit gain of at least $.99 b/(2\log 2)$. See [slit_check.py](slit_check.py) for interval checks.
