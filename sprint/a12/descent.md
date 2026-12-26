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
Suppose $\psi$ is holomorphic and real on the real axis in the open
$0.01$-neighborhood of $S$, with $|\Re\psi|\le10^{20}$ and
$|\psi'|,|\psi''|\le10^{28}$ there. In fact the derivative bounds are only
needed on $-2\cdot10^{-70}\le\Re w\le1$ and follow there from the real-part
bound alone. The $k$th positive Fourier coefficient of $\Re\psi$ on a
circle of radius $r=1/200$ about $w$ is $\psi^{(k)}(w)r^k/(2k!)$.

**Lemma.** For
$$
0<\epsilon\le10^{-70},\qquad -2\epsilon\le s\le1-\tfrac12\epsilon^{3/8},
\qquad v=1-s,\qquad
x=P(s)+\epsilon\frac{\psi'(s)}{Z'(s)},\qquad F=D+\epsilon\psi-xZ,
$$
the even function $H(y)=F(s)-\Re F(s+iy)$ satisfies
$$
 H'(y)\ge \frac{v y}{1000}\quad (0\le y\le1),\qquad
 H(y)\ge\frac{v}{2000}\min\{y^2,1\}\quad(y\in\mathbb R).
$$
In particular $F'(s)=0$, $F''(s)\ge v/1000$, and $x$ is strictly
increasing in $s$ because $Z'(s)\,dx/ds=F''(s)$ and $Z'(s)>0$.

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
For $-2\epsilon\le s<0$, the bounds on $Z'$ and $Z''$ imply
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

For $-2\epsilon\le s<0$, compare to $s=0$, whose drop equals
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

## Perturbation and conclusion

For $0\le y\le1$, the perturbation of $H_0'$ has magnitude at most
$$
 \epsilon\left|\Im\left(\psi'(s+iy)-\frac{\psi'(s)}{Z'(s)}Z'(s+iy)\right)\right|
 \le\epsilon\,10^{28}(1+200\cdot38)y\le10^{32}\epsilon y.
$$
For $y\ge1$ the perturbation of $H_0$ has magnitude at most
$\epsilon(2\cdot10^{20}+6\cdot200\cdot10^{28})<10^{32}\epsilon$.
Since $10^{32}\epsilon/v\le2\cdot10^{32}\epsilon^{5/8}<1/2000$,
the lemma follows by integration and conjugation.
