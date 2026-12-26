# A tangent estimate for the spherical moment argument

This elementary lemma is used in the [single harmonic
obstruction](harmonic.md). Let $a>0$, $.13\le s<1$, $d=1-s$,
$\tau=-\log s$ and
$$
 z=2a(e^{2\tau}-1)\le1,\quad x=a\tau,\qquad
 f(y)=\frac{2}{1+\sqrt{1-y}},\qquad
 w(r)=a f(2a(e^{2r}-1)),\quad \Phi(r)=\int_0^r w.
$$
Write $c=.985$ and
$$
 h=w(c\tau),\qquad B=c\tau h-\Phi(c\tau),\qquad
 A=e^B,\quad g=e^{-\Phi(\tau)}.
$$
By convexity $\Phi(r)\ge hr-B$ on its whole domain.
We claim that $g\ge 1-s/2$ and
$$
 \boxed{\quad
 \int_g^A\frac{d}{-v\log(1-d/v)}\,dv
 \le d h-.008 x^2.\quad} \tag{1}
$$
In the numerator $d$ is the scalar $1-s$.

First $x\le \tau/(2(e^{2\tau}-1))\le s/4$, since $\sinh\tau\ge\tau$.
Thus $\Phi(\tau)\le2x\le s/2$, proving the claim about $g$.
We prove the two estimates
$$
 A+g\le2,\qquad A-g\le h\tau-.02x^2. \tag{2}
$$
These suffice because the integrand in (1) equals
$\int_0^1(1-d/v)^u\,du$, an increasing concave function of $v>d$.
Jensen on $[g,A]$ bounds (1)'s integral by $(A-g)d/\tau$ and
$d/\tau>.4$ throughout.

## Elementary estimates

Write
$$
 q(u)=\frac{e^{2\tau u}-1}{e^{2\tau}-1},\quad
 b=B/x=\int_0^c(f(zq(c))-f(zq(u)))\,du,\quad
 e_0=\frac1x\int_c^1(f(zq(u))-f(zq(c)))\,du.
$$
Then $B+\Phi(\tau)=h\tau+x^2 e_0$. With $q=q(c)$,
$$
 0\le b\le c(f(q)-1),\qquad
 0\le e_0\le(1-c)\frac{e^{2\tau}-1}{\tau}\,(2-f(q)).
$$
The second bound uses convexity of $u\mapsto f(zq(u))$, comparing
the integral on $[c,1]$ to its trapezoid. Then
$(f(z)-f(zq))/z\le f(1)-f(q)$ by integration of the increasing
derivative of $f$. As $\tau$ increases, $q$ decreases. This follows
by expressing $q$ as the mass of $[0,c]$ under density proportional
to $e^{2\tau u}$ on $[0,1]$ and differentiating. Thus the upper
bound for $b$ increases with $s$ and that for $e_0$ decreases.
The resulting loose numerical bounds are
$$
 \begin{array}{c|ccc}
 s&b\le&e_0\le& x\le\\ \hline
 [.13,.25]& .647&.171&.047\\
 [.25,1)& .771&.057&.25
 \end{array}
$$
For details, at $.13$ and $.25$ respectively one may use
$2.0402<\tau<2.0403$, $1.3862<\tau<1.3864$ and
$.9395<q<.9398$, $.9564<q<.9567$ from
$q=(e^{-.03\tau}-s^2)/(1-s^2)$.
The log brackets follow by exponentiating the endpoints using
the series through degree 16 with remainder at most twice the first
omitted term, and the negative exponentials for $q$ use the
alternating series through degrees three and four.
At $s=1$ the limiting $q$ is $c$.

In both rows, $e^B<1.214$ and
$A-1\le x(b+1.214 x b^2/2)<.87x$,
whereas $1-g\ge1-e^{-x}\ge .875x$.
This proves the first part of (2). For the second,
$$
 A-g \le h\tau+x^2(e_0+e^B b^2/2-1/2+x/6),
$$
since $u-1+e^{-u}$ increases for $u\ge x$ and at $x$ is at least
$x^2/2-x^3/6$. In the first row $e^B<1.032$ and in the second
we can use $1.214$. The displayed coefficient of $x^2$ is below
$-.02$ in both rows. This proves (2) and the lemma.
