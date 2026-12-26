# Explicit vertical descent for the perturbed real saddles

This quantifies the argument in Peng–Wu, §§3, 4 and 15.1 (local copy in
papers/pengwu-sprint.txt). Write
$$
T=\pi/2,\qquad p=1/T,\qquad
Z(w)=\frac{w}{1-w}\cot(Tw),\qquad
P(w)=\frac w{Z(w)},\qquad
D'(w)=P(w)Z'(w)=\frac1{1-w}-\frac{\pi w}{\sin(\pi w)},\quad D(0)=0.
$$
All removable singularities are filled in. Write $S=\{0\le\Re w\le1\}$.
**Lemma.** Fix $-10^{-4}\le s<1$, put $v=1-s$ and suppose $h$ is
holomorphic on a neighborhood of the vertical line through $s$ and
real on the real axis. Suppose the following bounds hold for
nonnegative $M_0,M_1,M_2$:
$$
\begin{gathered}
 |h'(s)|\le M_1,\qquad
 |h''(s+iy)|\le M_2\ \ (|y|\le1),\qquad
 \Re h(s+iy)-h(s)\le M_0\ \ (|y|\ge1),\\
 M_2+76M_1\le v/1000,\qquad M_0+12M_1\le1/40000.
\end{gathered}
$$
With
$$
 x=P(s)+\frac{h'(s)}{Z'(s)},\qquad F=D+h-xZ,
$$
the even function $H(y)=F(s)-\Re F(s+iy)$ satisfies
$$
 H'(y)\ge \frac{v y}{1000}\quad (0\le y\le1),\qquad
 H(y)\ge\frac{v}{2000}\min\{y^2,1\}\quad(y\in\mathbb R),
 \qquad H(y)\ge1/40000\quad(|y|\ge1).
$$
In particular $F'(s)=0$, $F''(s)\ge v/1000$, and $x$ is strictly
increasing in $s$ on any interval of validity for the same $h$,
because $Z'(s)\,dx/ds=F''(s)$ and $Z'(s)>0$.

## Elementary bounds

On $-\tfrac12\le\Re w\le\tfrac32$, the maximum principle gives
$$
 |Z|\le3,\qquad |D'|\le7.
$$
On the two vertical edges $|\cot(Tw)|=1$, $|w/(1-w)|\le3$,
$|1-w|^{-1}\le2$, and $|\sin(\pi w)|=\cosh(\pi y)$ for $y=\Im w$.
Here $|w|\le(9/4+y^2)^{1/2}\le(3/2)\cosh(\pi y)$.
At vertical infinity $|Z|\to1$ and $D'\to0$ uniformly by the exponential
formula for cotangent and the displayed expression for $D'$. Hence
truncated rectangles suffice. Cauchy's estimates of radius $2/5$ give
$$
 |Z'|\le8,\quad |Z''|\le38,\quad |Z'''|\le300,
 \quad |D''|\le18,\quad |D'''|\le88
 \qquad(-0.1\le\Re w\le1.1).
$$

For $w=s+iy\in S$, the Peng–Wu signs are
$\Re Z'(w)>0$ and, for $y>0$, $\Im Z'(w)>0$.
Here is the boundary proof with a quantitative interior estimate.
On the left edge $Z(iy)=a_0(1+iy)$ with $a_0=y\coth(Ty)/(1+y^2)$.
For $y>0$,
$$
 \frac{a_0'}{a_0}=\frac{1-y^2}{y(1+y^2)}-\frac{\pi}{\sinh(\pi y)}<0,\qquad
 \frac{(y a_0)'}{a_0}=\frac2{1+y^2}-\frac{\pi y}{\sinh(\pi y)}
 \ge\frac1{1+y^2}.
$$
For the first inequality when $0<y<1$, compare $\sinh(\pi y)/(\pi y)$
termwise with $(1+y^2)/(1-y^2)$, since the nonconstant coefficients
$\pi^{2j}/(2j+1)!$ start below $2$ and decrease. For the second,
$\sinh(\pi y)/(\pi y)\ge1+y^2$. On the right
$Z(1+iy)=(1+iy)\tanh(Ty)/y$, whose real part decreases for $y>0$
by $\sinh(\pi y)>\pi y$, while the imaginary part has derivative
$T\operatorname{sech}^2(Ty)>0$. Now $\Re Z'=\partial_y\Im Z$ and
$\Im Z'=-\partial_y\Re Z$. The harmonic minimum principle on $S$ and its
upper half proves the signs, using conjugation, the real-axis values
and $Z'\to0$ uniformly at vertical infinity (by the cotangent formula).

On both edges for $|y|\le2$, $\Re Z'>1/100$. The left edge gives at
least $p/(1+y^2)^2$ by $y\coth(Ty)\ge p$, and the right gives at least
$T/\cosh^2\pi$. Here $\cosh\pi<12$, by $\pi^2<10$ and the series
through degree six followed by a geometric bound from degree eight with
ratio $1/9$. Compare $\Re Z'$ on $[0,1]\times[-2,2]$ with the harmonic
function
$$
 \frac{\cos(\pi y/4)\cosh(\pi(s-1/2)/4)}{100\cosh(\pi/8)}.
$$
It is zero on the horizontal edges and at most $1/100$ on the vertical
edges. Since $\cos(\pi/4)>2/3$ and $\cosh(\pi/8)<6/5$ by its series,
$$
 \Re Z'(s+iy)\ge1/200 \qquad(0\le s\le1,\ |y|\le1).
$$
The sign of $\Im Z'$ also gives $Z''(s)\ge0$ on $[0,1]$ by letting
$y\downarrow0$ in $\Im Z'(s+iy)/y$. Hence $p\le Z'(s)\le T$ there
by the endpoint values. For $-10^{-4}\le s<0$, the bounds on $Z'$ and $Z''$ imply
$Z(s),Z'(s)>1/2$ from $Z(0)=Z'(0)=p$. In particular $|P(s)|\le2|s|$
there.

## Unperturbed drop

Write $H_0(y)$ for the drop with $F_0=D-P(s)Z$. For $s\in[0,1]$,
$y>0$ and $w=s+iy$,
$$
\begin{aligned}
 H_0'(y)&=\Im\{(P(w)-P(s))Z'(w)\},\\
 \Im P(w)&=\frac{v(\sinh(\pi y)-\pi y)+y(\pi v-\sin(\pi v))}
 {\cosh(\pi y)-\cos(\pi v)},\\
 \Re P(w)-P(s)&=\frac{\cosh(\pi y)-1}{\cosh(\pi y)-\cos(\pi v)}
 \big(y\coth(Ty)-P(s)\big).
\end{aligned}
$$
Both terms in the product expansion of $H_0'$ are nonnegative for all
$y>0$, as $P(s)=v\cot(Tv)\le p$. For $0<y\le1$, the numerator of
$\Im P$ is at least $vy(5y^2+2v^2)$ using $\pi^3/6>5$ and
$\pi v-\sin(\pi v)\ge2\pi v^3/3$. The latter follows by integrating
$1-\cos t=2\sin^2(t/2)\ge2t^2/\pi^2$ for $0\le t\le\pi$.
The denominator is at most $11y^2+5v^2$ by
$\cosh(\pi y)-1\le(\cosh\pi-1)y^2$ and $1-\cos t\le t^2/2$.
Thus $\Im P(w)\ge(2/5)vy$, and
$$
 H_0'(y)\ge vy/500 \quad (0\le y\le1),\qquad
 H_0(y)\ge v/1000 \quad (y\ge1)
$$
by the quantitative interior estimate and monotonicity.

For $-10^{-4}\le s<0$, compare to $s=0$, whose drop equals
$\tfrac12\log(1+y^2)$ by the formula for $D'(iy)$.
For $0\le y\le1$,
$$
 \left|H_0'(y)-\frac{y}{1+y^2}\right|
 \le(88+2\cdot38)|s|y.
$$
Indeed, the horizontal difference $D'(s+iy)-D'(iy)$ has imaginary
part at most $88|s|y$ in absolute value by integrating $D'''$ on
the rectangle from $0$ to $s+iy$, since all derivatives are real on
the real axis. Also $|\Im Z'(s+iy)|\le38 y$.
For $y\ge1$ the drops differ by at most
$2\cdot7|s|+2\cdot3|P(s)|\le26|s|$. Thus both displayed lower bounds
for $H_0$ persist in this range of $s$.

## Tail bound independent of the curvature

We further have $H_0(y)\ge1/20000$ for all $y\ge1$. The preceding
bounds suffice if $v\ge1/20$. Otherwise it suffices to check $y=1$
by monotonicity. Write $a=\Re Z(1+i)=\tanh(T)$. At $s=1$ the drop
at height 1 is
$$
 \log(T/a)-1+pa\ge (1-pa)^2/2>1/18.
$$
Here $\Re D(1+i)-D(1)=\log(a/T)$ follows by integrating
$\partial_y\Re D(1+iy)=\partial_y\log(\tanh(Ty)/y)$, since
$P(1+iy)=y\coth(Ty)$. For $s=1-v$, the difference from this drop is
$$
 D(s)-s-D(1)+1 -(p-P(s))a
 +\Re\int_s^1 (P(r+i)-P(s))Z'(r+i)\,dr .
$$
The first four terms together are nonnegative by
$D'(r)=P(r)Z'(r)\le pT=1$ on $[0,1]$. Also
$0\le p-P(s)\le Tv^2/2\le v^2$ by $\sin(Tv)\le Tv$ and
$\cos(Tv)\ge1-(Tv)^2/2$. In the integral,
$\Re P(r+i)\ge P(r)\ge P(s)$ by the preceding formula and monotonicity
of $P$ (take $y\downarrow0$ in $\Im P(r+iy)/y$). Moreover
$$
 0\le\Im P(r+i)\le(1-r)\frac{\sinh\pi}{\cosh\pi-1}\le2(1-r).
$$
Since $|Z'|\le8$ and $\Re Z'>0$, the real part of the integral is
at least $-8v^2$. Therefore $H_0(1)\ge1/18-9v^2>1/20000$.

## Perturbation and conclusion

For $0\le y\le1$, the perturbation of $H_0'$ has magnitude at most
$$
 \left|\Im\left(h'(s+iy)-\frac{h'(s)}{Z'(s)}Z'(s+iy)\right)\right|
 \le(M_2+2\cdot38M_1)y\le vy/1000.
$$
For $y\ge1$ the decrease in $H_0$ caused by the perturbation is at most
$M_0+6\cdot2M_1\le1/40000$. This is at most half the lower bound
$\max(v/1000,1/20000)$ for $H_0$. The lemma follows by integration and
conjugation.

## Applications

1. **Small analytic perturbation.** Let $h=\epsilon\psi$ with $\psi$
   real symmetric and holomorphic on the open $0.01$-neighborhood of
   $S$, and $|\Re\psi|\le10^{20}$ there. On
   $-2\epsilon\le s\le1-\tfrac12\epsilon^{3/8}$ and for
   $0<\epsilon\le10^{-70}$, take $M_0=2\cdot10^{20}\epsilon$,
   $M_1=M_2=10^{28}\epsilon$. The derivative bounds follow since the
   $k$th positive Fourier coefficient of $\Re\psi$ on a circle of radius
   $r=1/200$ about $s+iy$ is $\psi^{(k)}(s+iy)r^k/(2k!)$.
   The first smallness condition follows from
   $154\cdot10^{28}\epsilon^{5/8}<1/1000$, and the second is immediate.

2. **Larger rational perturbation.** Suppose in addition
   $|\psi'|,|\psi''|\le10^{10}$ on $-0.01\le\Re w\le1$, $|\Im w|\le1$,
   as for the [rational tilt](../lead/exponent/tilt.md). The same
   conclusion holds for **all $0<\epsilon\le10^{-25}$**, including
   $10^{-29}$. Take $M_0=2\cdot10^{20}\epsilon$,
   $M_1=M_2=10^{10}\epsilon$. Then
   $154\cdot10^{10}\epsilon^{5/8}<1/1000$ and
   $(2\cdot10^{20}+12\cdot10^{10})\epsilon<1/40000$.

3. **Poisson perturbation.** Take the [displaced-edge tilt](../a14/README.md)
   with $0<b\le10^{-16}$ and $-2b<s\le1-b^{.43}$. The estimates there
   give $M_1=2b$, $M_2=20100b$, and we can take $M_0=10^{-6}$.
   Indeed $\Re U$ stays in $[0,10^{-6}]$, the real part of the linear
   term stays constant vertically, and
   $\Re(z/(\sqrt b+z))$ is minimized on each vertical line at height
   zero for $\Re z>0$. Now $20252 b^{.57}<1/1000$ and
   $10^{-6}+24b<1/40000$. Only lines strictly inside the analytic
   strip are needed.

### Coverage for the rational tilt

Here $\psi(0)=0$, $\psi'(0)=1$, and $|\psi'(1)|\le9$ since
$\psi'(1)=-5\phi(1)-1/2$ and $|\phi(1)|\le8/5$ in the rational
tilt notation. For $0<\epsilon\le10^{-25}$, put $A=D+\epsilon\psi$,
$X=A'/Z'$. Every $x\in[0,p-\epsilon^{3/4}]$ has a unique saddle
$s(x)$ with $X(s(x))=x$ on the interval in application 1. Indeed
$D'(0)=0$, $D''(0)=1$, and
$$
 A'(-2\epsilon)\le-\epsilon+(176+2\cdot10^{10})\epsilon^2<0.
$$
At $s=1-v$, $v=\tfrac12\epsilon^{3/8}$, we saw $p-P(s)\le v^2$.
Since $|\psi'(s)|\le9+10^{10}v<12$, we have
$$
 p-X(s)\le\tfrac14\epsilon^{3/4}+24\epsilon<\epsilon^{3/4}.
$$
Strict increase was proved in the lemma. The sign of $A'=Z'X$ shows
that $A$ has its minimum on this interval at $s(0)\in(-2\epsilon,0)$.
For $-2\epsilon\le t\le0$ we have
$$
 |A(t)-t^2/2-\epsilon t|
 \le(88/6)|t|^3+10^{10}\epsilon t^2/2
 \le3\cdot10^{10}\epsilon^3.
$$
Completing the square and testing $t=-\epsilon$ give
$$
 \left|A(s(0))+\tfrac12\epsilon^2\right|\le3\cdot10^{10}\epsilon^3.
$$
The allowed perturbation sizes here concern vertical descent and real
saddle coverage only. Bounds for the shifted primal contour and the
high-energy integral require separate estimates.
