# A quartic correction reaches the unit-circle ratio 2.09

**Theorem.** Under the hypotheses of [the Laguerre packet](laguerre.md)
with $m\ge10^{24}$ and squared scaled separation $q\ge .6366$, one has
$$
 |z-i|^m\|A_z\|_{2\to2}\le100M
 \qquad(D=b/a\ge D_0=2.09).
$$
The result at $D_0=2.11$ uses just the classical spherical code bound.
The proof changes only the auxiliary spectral density, the estimates
on its Fourier transform, and the final scalar checks from that note.
A correction in the generating function of the Laguerre polynomial
suppresses the critical range of its Cauchy integral. We first prove
that this correction still gives a positive spectral density.

## A uniform coefficient bound

Use the notation
$$
 k=\lfloor .999999m\rfloor,\quad \alpha=k/m,\quad
 p_0=\frac{\alpha}{1+\alpha},\qquad
 N=\lfloor .09m\rfloor,\quad \nu=N/m,\quad
 Q(z)=1+33(z-p_0)^4.
$$
For all $Y\ge0$,
$$
 [z^k]e^{zY}Q(z)^N\ \ge\ .01\,Y^k/k!. \tag{1}
$$
This coefficient is zero at $Y=0$ since $4N<k$. For $r>0$ put
$d=r-p_0$, $b=rQ'(r)/Q(r)$ and
$$
 B=r\sup_{v\ge d^2}\frac{66v}{1+33v^2}.
$$
We use the elementary inequalities
$$
 -3<b<8,\qquad b+B<11,\qquad r^4<Q(r). \tag{2}
$$
They are checked by [quartic.py](quartic.py) in intervals of length
$.0001$ up to $r=3$, using the maximum at $v=1/\sqrt{33}$ unless
$d^2$ exceeds this value. Above 3 one has $d\ge5r/6$,
$0<b\le4r/d$ and $B\le2r/d^2$, which suffice. For any real angle
$\theta$, putting $u=1-\cos\theta$, one gets
$$
 \log\frac{|Q(re^{i\theta})|}{Q(r)}
 \le \log\frac{1+33(d^2+2rp_0u)^2}{1+33d^4}\le Bu
$$
by $2p_0\le1$ and the derivative of $\log(1+33v^2)$.

Fix $Y>0$ and choose $r>0$ so $rY/m+\nu b=\alpha$. This exists by
continuity and (2) at the endpoints. Write $a=rY/m\in(.27,1.27)$.
The normalized coefficient integrand is
$$
 J(\theta)=e^{m(a(e^{i\theta}-1)-i\alpha\theta)}
           \left(\frac{Q(re^{i\theta})}{Q(r)}\right)^N.
$$
We have $|J|\le e^{-.009 m u}$ as $a-\nu B=\alpha-\nu(b+B)>.009$.
Also $f=m^{-1}\log J$ near zero has $f(0)=f'(0)=0$ and
$$
 .009\le\beta=-f''(0)=a+\nu (b+r^2Q''(r)/Q(r)-b^2)<9 .
$$
The lower bound follows from the real modulus bound and the upper
from $r^2Q''/Q\le396/\sqrt{33}$ by (2).

For complex $|\theta|\le .04$ one has $|e^{i\theta}-1|<.041$.
The relative change of $Q$ is at most
$(1+33^{1/4}\cdot .041)^4-1<.46$ by (2) and
$|d|/Q(r)^{1/4}\le33^{-1/4}$. Thus $f$ is analytic and bounded by 2
there using the logarithm zero at the origin. Cauchy's estimates give
$$
 |m f(t/\sqrt m)+\beta t^2/2|\le
 \frac{4 |t|^3}{.04^3\sqrt m}\le .0625\qquad(|t|\le100).
$$
In this range $\Re J(t/\sqrt m)>0$, and on $|t|\le .2$ it exceeds
$.7$. On $100\le|t|\le\pi\sqrt m$ the modulus is at most
$e^{-.0018t^2}$ by $1-\cos\theta\ge2\theta^2/\pi^2$.
The integral of this majorant over $|t|\ge100$ is below $.001$.
Hence the real normalized circle integral is at least $.04/\sqrt m$.
Restoring the Cauchy factors proves (1), since $Q(r)\ge1$ and
$$
 \frac{Y^k}{k!}\le\frac{e^k(Y/k)^k}{\sqrt{2\pi k}}
 \le \frac{r^{-k} e^{rY}}{\sqrt m}.
$$

## Fourier estimates

Keep $c=(D_0-1)/2$, $s=c/(1+\alpha)$,
$H(\alpha)=(1+\alpha)\log(1+\alpha)-\alpha\log\alpha$.
Use $p_t(y)=t^{-m}K_{1/t}(y)$ for the Gaussian density (the scalar
$p_0$ above denotes the polynomial center). Set
$$
 L=\frac{\Gamma(m+k)}{\Gamma(m)\Gamma(k+1)}
   \ge\frac{e^{mH(\alpha)}}{5\sqrt m},\quad
 p(y)=\frac{p_s(y)}L [z^k] e^{z\pi\|y\|^2/s} Q(z)^N,
 \qquad \psi(v)=\int p(y)e^{2\pi i\langle y,v\rangle}\,dy.
$$
The bound on $L$ follows from Stirling's inequalities. By (1) the
new density is at least $.01$ times the original Laguerre density,
so $\int p_c^2/p\le10^5$ by (1) of [that proof](laguerre.md#the-spectral-distribution).
No normalization of the mass of $p$ is needed.

For $R=|v|^2$ the exact identity
$$
 L\psi(v)=[z^k](1-z)^{-m}\exp(-msR/(1-z))Q(z)^N
$$
follows by Gaussian integration as before. On $z=r e^{i\theta}$,
$0<r<1$, put
$$
 W=-H(\alpha)-\alpha\log r-\log|1-z|+\nu\log|Q(z)|,
 \qquad C=s\Re(1/(1-z)).
$$
The Cauchy bound is $|\psi(v)|\le
5\sqrt m\int_{-\pi}^{\pi}\exp(m(W-CR))\,d\theta/(2\pi)$.

For $R\le.45$ take $r=p_0$. With $J_0=2\alpha(1+\alpha)>3.99$ and
$u=1-\cos\theta$,
$$
 W=-\tfrac12\log(1+J_0u)+\nu\log|Q(z)|,\qquad
 c-C=\frac{c\alpha(1+2\alpha)u}{1+J_0u}.
$$
Here $|Q(z)|\le1+132p_0^4u^2\le(1+J_0u)^2$. Thus
$W+R(c-C)\le-.12\log(1+J_0u)\le-.12u$ using $c\le.56$ and
concavity of the logarithm on $0\le u\le2$. Integrating the Gaussian
bound from $u\ge2\theta^2/\pi^2$ gives $|\psi(v)|\le10e^{-mcR}$.

For $R>.45$ use $r=.735$, retaining $W,C$ as functions of $\theta$.
In particular $C>0$. This circle integral replaces the previous
gamma mixture, so there are no tails in the mixture parameter.

## Transfer to the packets

Use [the same packets](laguerre.md#packet-identities) with the new $p$.
The mixed identity is unchanged, and
$\|F\|^2\le2\cdot10^5 M\ell^{-m}\|A_z u\|_4^4$, now writing $u$ for
the input vector. In $\|H\|^2$ the short part costs at most
$30M^2\ell^{-m}\|u\|_4^4$ by the same Schur estimate with
$|\psi(G)|\le10K_c(G)$ there. Indeed the [cap table](laguerre.md#radial-estimates-and-scalar-verification)
gives radial sum at most $1+e^{-.006m}$ for $K_{.544}$ up to squared
radius $.45$. The checks from $.15$ to $.45$ have exponent below
$-.007$ before polynomial costs.

For the long part apply [the opposite residual bound](laguerre.md#the-middle-range-of-the-mixture)
separately for every $\theta$, with
$$
 h=C+\delta+(1+\ell)/4,\qquad
 \kappa=h+(1+\ell)/4,\qquad \delta=(D-D_0)/2.
$$
It suffices to check for every center $p'$ that
$$
 e^{mW}(\kappa/h)^m\!
 \sum_{|X_l-p'|^2\ge .45(h/\kappa)^2}
 K_\kappa(X_l-p')\le e^{-.0001m}. \tag{3}
$$
Again it suffices to take $D=D_0$ by monotonicity. The cap table is
the one for $2.1215$ when $D_0=2.09$ and the one for $2.135$ when
$D_0=2.11$. The following three expressions are below $-.0002$
throughout, by [the interval check](quartic.py):
$$
 \begin{split}
 &W+\log(\kappa/h)+.013-.45h^2/\kappa,\\
 &W-\log h+\epsilon-I_-(\kappa Y),\\
 &W-\log h+\epsilon_{\rm last}.
 \end{split}
$$
The first applies through squared radius $.337$, the second on a
finite interval of the table with cap error $\epsilon$ and upper
endpoint $Y$, and the third on its infinite interval. Here
$I_-(x)=x-1-\log x$ below 1 and zero otherwise. The check uses
$1-\cos\theta$ as a real interval variable in $[0,2]$, with
$\alpha\in[.999998,.999999]$ and $|\nu-.09|\le 2\cdot10^{-20}$.
It computes $|Q(z)|^2$ by expansion of the quartic and checks
$\kappa<2$. Thus (3) follows by the same partial summation, absorbing
the polynomial factors.

The long part costs at most
$5\sqrt m\cdot8M^2 e^{-.0001m}\ell^{-m}\|u\|_4^4$. Combining the
two parts gives $\|H\|^2\le31M^2\ell^{-m}\|u\|_4^4$. Cauchy–Schwarz
and the spectral radius argument give the stated operator norm since
$31\cdot2\cdot10^5<100^4$ and $M\ge1$.

Run from the root with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 8 venv/bin/python -B sprint/a42/quartic.py
~~~
