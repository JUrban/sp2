# A polynomial dual envelope from $m=10^{14}$

Under [the crossing and normalization hypotheses](../a15/README.md) with $p=2/\pi$, for all real $m\ge10^{14}$,
$$
 \int_{[0,p]}e^{-mB(x)}\,d\nu(x)+\int_{[p,1]}(ex)^{-m}\,d\nu(x)\le m^2 .
$$
We follow the dual-envelope section of that proof. Only its saddle and dilation lemmas require changes, detailed below. In particular we use $W(w)=e^{w^2}$ here. We recover both original lemma constants, so the final substitution $1000\sqrt m(4+500m)+500m<m^2$ suffices. The two estimates below use their respective source notes' notation independently. The [scalar checks](polynomial.py) use Arb, with the local drop and fourth derivative from [our gamma note](gamma.md).

## The saddle

In [the uniform saddle lemma](../a15/saddle.md) put $\sigma=m^{-1/3}$ and keep $\lambda=\max(1-s_x,\sigma)$, $s=1-\lambda$, $h=(m\lambda)^{-1/2}$, $F=D-xZ$. We claim
$$
 F(s)-\Re F(s+iy)\ge .3\lambda\min(y^2,.01^2)
 \quad (y\in\mathbb R).
$$
For $|y|\le.01$, apply [the uniform local drop](gamma.md#a-uniform-local-drop) with $P(s)$ in place of $x$. The perturbation costs at most $19\sigma\lambda y^2$ since $x-P(s)$ vanishes unless $\lambda=\sigma$, in which case $0\le x-P(s)\le\chi\lambda^2$ for $\chi=T^2/3<1$. For larger heights use the derivative of the drop
$$
 \Im P(s+iy)\Re Z'(s+iy)+(\Re P(s+iy)-x)\Im Z'(s+iy).
$$
For $.01\le y$ this is nonnegative. Indeed
$$
 \Re P(s+iy)-P(s)
 =\frac{\cosh(\pi y)-1}{\cosh(\pi y)-\cos(\pi\lambda)}(y\coth(Ty)-P(s))
$$
by [unperturbed descent](../a12/descent.md#unperturbed-drop). When $\lambda=\sigma$, the fraction is at least $1/2$ by $\lambda<.01\le y$, and $y\coth(Ty)-p\ge.01\coth(.01T)-p>10^{-5}$ by monotonicity. Thus $\Re P(s+iy)\ge x$ in both cases. This proves the claim by conjugation.

Use the Gaussian comparison with the cubic phase in (4) of the saddle lemma. We have $.3\le a=F''(s)/(2\lambda)\le1.24$ by the new drop and
$$
 F''(s)=P'(s)Z'(s)+(P(s)-x)Z''(s)\le(T^2+38\sigma)\lambda ,
$$
since $P'(s)\le T\lambda$ and $Z'(s)\le T$. For $|hu|\le.01$ both moduli are bounded by $e^{-.3u^2}$. The error up to this height after division by $h\exp(s^2+mF(s))/(2\pi)$ is at most
$$
 \sigma\int_{\mathbb R} (2|u|+u^2+105u^4)e^{-.3u^2}\,du<.07 ,
$$
using $h,mh^4\le\sigma$ and $|F^{(4)}|\le2500$. Both tails cost less than $.001$ each. Write $r=.01/\sigma$ and bound them by $\sqrt{\pi m}e^{-.3r^2}$ for the exact integral and $e^{-.3r^2}/(.3r)$ for the Gaussian.

For $\lambda\le.00005$, $|F''(1)|\le38\lambda^2$ and $|F'''(t)+2\chi|\le2500\lambda+300\lambda^2$ on $[s,1]$. Thus $a\ge.75$ by integration, $0\le c=-F'''(s)/(6\sqrt{m\lambda^3})\le.3$ and $-1.3\le b=\sqrt{m/\lambda}F'(s)\le0$, since $|b|\le\chi T$ when $\lambda=\sigma$. For $\lambda>.00005$, $b=0$ and
$$
 |c|\le\frac{1.65+2800\lambda}{6\sqrt{m\lambda^3}}<.09.
$$
Hence $bc\le0$ and $1-b^2/(4a)-15c^2/(16a^3)>.23$ throughout. Using the cosine estimate of the saddle lemma, the divided integral exceeds $.23\sqrt{\pi/1.24}-.072$. Restoring the prefactor gives its stated lower bound $.001m^{-1/2} e^{-mB(x)}$.

## The dilation average

In [the dilation lemma](../a15/mellin.md) we improve the constant in its sine bound (2) to $1.4$. For $A\le\pi$ use the same proof. For $A>\pi$ retain the cost $.884$ on $[0,1]$.
For $l\pi\le A\le r\pi$ take
$$
 (l,r,u_*)=(1,1.6,1.47)\quad\text{or}\quad(1.6,2,1.54).
$$
Then $0\le\phi(u)\le\pi$ on $[u_*,\sqrt3]$. Together the rest and tail cost at most $\log u_*+2/(3\sqrt3\pi l)<.51$. For $A\ge2\pi$ set $c=1.3$ and apply the decreasing weight bound on the whole interval $[c,\infty)$, since $-\phi$ is strictly increasing with weight $2/(3Au(u^2-1))$. This gives at most $\log c+2/(3\pi c(c^2-1))<.51$ beyond 1. The conclusion $-.884-.51>-1.4$ also applies with a unimodal weight of height one by superlevel integration.

Use (3) there, setting $L=60$ and $Y=2m^{-1/4}$. Improve (4) to
$$
 \int_{\mathbb R}|F(1+v/\sqrt m)-e^{-v^2/2}|\,dv\le25/\sqrt m.
$$
For $|v|\le\sqrt m/2$ both terms are at most $2e^{-v^2/3}$ since $I(1+t)\ge t^2/3$ for $|t|\le1/2$. By the log series the difference of the logarithms is at most $(2|v|+2|v|^3/3)/\sqrt m$. This part therefore costs at most $24/\sqrt m$. The tails cost at most $e\sqrt m\exp(-(m-1)/12)+4e^{-m/8}/\sqrt m$ by $I\ge1/12$ on the positive $h$ tail and integrating $e^{-I(h)}/h=e^{1-h}$. We retain $\int_0^\infty F(h)dh\le3/\sqrt m$.

On $0\le y\le L/\sqrt m$ replace $F$ by the Gaussian and the cutoff by $V=(X-1)\sqrt m$ in scaled coordinates $s=y\sqrt m$, $v=(h-1)\sqrt m$. The costs are bounded by $25L/\sqrt m$ and $1.3L^3/(3\sqrt m)$ respectively since $X(1-a(y))\le T\chi y^2$. The remaining exponential differs from one by at most
$$
 s^2/m+(2s+.55s^3)/\sqrt m
$$
by $|B(y)-y|\le .55 y^3$ as in the gamma argument. Multiply this by the bound $2/s$ on the modulus of the truncated Gaussian Fourier integral, by parts in $v$. Total cost of all three changes is at most
$$
 \frac{29L+2.4L^3/3}{\sqrt m}+\frac{L^2}m<.018 .
$$
The resulting real integral is at least $\pi/2-.0001$ by the same Gaussian inversion and half-wave pairing.

For larger heights the remainder $R$ in the two integrations by parts costs at most $4.04/L<.068$. In fact $|F'(H)|+\int_0^H |F''(h)|dh\le\int_0^\infty |F''(h)|dh\le4.04\sqrt m$ by the original extrema calculation, using $F'(\infty)=0$. This leaves (5). For $y\ge.1$ the same estimate $6000/\sqrt m+2e^{-mI(1/2)}$ gives a cost below $.001$. On $Y\le y\le.1$, the same argument with $\theta''\le-y$ gives the bound $6/\sqrt{mY}$ on the unweighted exponential integral over any subinterval. Indeed the three pieces in that proof cost at most $2/\sqrt{mY}$ each. This yields a weighted cost at most $6(1+2/m)/\sqrt{mY^3}<.039$.

On $[L/\sqrt m,Y]$ the phase estimate becomes
$$
 |yH-B(y)-((X-1)y-\chi(X-2/3)y^3)|\le2 y^5 .
$$
Indeed the fourth-degree coefficients of $a,d$ are $2T^4/15,7\pi^4/360$, respectively, by series division. The higher tails are bounded by $192 y^6/(1-4y^2)$ by the original Cauchy argument. Thus $2T^5/15+7\pi^4/1800+192(T+1)Y^2/(1-4Y^2)<2$ suffices. The resulting replacement, including the $e^{-y^2-2iy}$ factor, costs at most
$$
 (1+2/m)(Y^2/2+2Y+2mY^5/5)<.006.
$$
The remaining integral with unimodal weight $F(H)$ is at least $-1.4(1+2/m)$. Finally
$$
 \frac{\pi m}{e} J(x)\ge
 \pi/2-.0001-.018-.068-.001-.039-.006-1.4(1+2/m)>.038.
$$
This gives $m J(x)>.01$, and $|mJ(x/2)|<.001$ follows as in the dilation lemma. Hence its full assertion holds.
