# Endpoint descent on the cut strip

Here the tilt is [Astra 14's slit function](../a14/slit.md), with
$0<b<2\cdot10^{-10}$, $d=2b$, $Y_0\ge3.7$, $A=\cosh(\pi Y_0)$,
and $c=.318$. Write
$$
 U(w)=\frac{c}{A}\frac{\sin(\pi w)/A}{1+\sqrt{1-(\sin(\pi w)/A)^2}},
 \quad z=w+d,\quad
 h(w)=U(w)-\lambda b z-6b^2\frac{z}{.1\sqrt b+z}.
$$
Allow $8\sqrt b\le\lambda\le .002$. Define $v=1-s$,
$X(s)=P(s)+h'(s)/Z'(s)$, $F=D+h$ and $F_x=F-xZ$.
For every $-d\le s\le1$ and $x=X(s)$, including $s=1/2$ with
either bank value on the cuts, one has
$$
 F_x(s)-\Re F_x(s+iy)
 \ge \left(\frac{v}{2000}+\frac b{20}\right)\min(y^2,1),
 \qquad
 Z'(s)X'(s)=F_x''(s)\ge\frac{v}{1000}+\frac b{10}.
$$

## Short heights

The estimate $|h'(s)|\le1.01b$ from the slit note persists throughout
the stated range of $\lambda$. Also $|U'''|\le4000b$ for $|\Im w|\le1$.
Indeed $|\sin(\pi w)|,|\cos(\pi w)|\le\cosh(1.1\pi)<18$ up to
height $1.1$ and $A>54000$. Thus $|U'|\le20b$ there by the explicit
derivative in the slit note, and one uses Cauchy's estimate with
radius $.1$. The function $\Re U$ vanishes on the right boundary,
so for $0\le y\le1$
$$
 |\partial_y^2\Re U(s+iy)|\le4000bv,\qquad
 |\partial_y\Re U(s+iy)|\le4000bvy.
$$
The linear term in $h$ has constant real part on every vertical
line and the last term has nonincreasing real part for $y\ge0$.

For $V_s(y)=Z(s)-\Re Z(s+iy)$ the derivative of the drop differs
from the unperturbed derivative by
$$
 -\partial_y\Re h(s+iy)-h'(s)V_s'(y)/Z'(s).
$$
By [the strip estimates](descent.md), $Z'(s)\ge1/2$ and
$|V_s'(y)|\le38y$. For $s<1/2$ this covers a cost of at most
$77by\le154bvy$ from the second term. For $s\ge1/2$ that term is
nonnegative, since $U'(s)\le0$ by the cosine in the explicit derivative,
and $V_s'(y)\ge0$. Including the unperturbed bound $vy/500$, the
resulting derivative is at least $.0019vy$ in both cases. This suffices
when $v\ge10^{-4}$. For $v\le10^{-4}$ one has
$-h'(s)\ge-U'(s)\ge.9b$ directly from $\cos(\pi s)\le-.9$, and
$V_s'(y)\ge.3y$ by the [right-edge estimate](poisson.md). Therefore
the second term alone adds at least $.135by$, as $Z'(s)<2$.
This proves the claimed curvature and the bound up to height one.

## Long heights and cuts

For $|y|\ge1$, the unperturbed drop is at least
$\max(v/1000,1/20000)$ by [the uniform tail estimate](descent.md).
The perturbation can reduce it by at most
$2\cdot6\cdot10^{-6}+6\cdot2.02b<1.3\cdot10^{-5}$, by $|U|<6\cdot10^{-6}$
on both sides, the favorable rational term, and $|Z|\le3$.
This leaves the claimed lower bound, including at the cuts.
For $x\in[0,X(1)]$ the inverse $s_x=X^{-1}(x)$ exists since
$X(-d)<0$ by $D'(-d)\le-d+44d^2$.
The [high-energy estimate](poisson.md) applies unchanged,
since $p-2b\le X(1)\le p-.2b$ by the endpoint derivative bounds.

For a contour shift of a single low energy through the cuts, the
two bank integrals are exponentially small even after factoring out
$\exp(m F_x(s_x))$. Indeed $D(s_x)\ge0$ by $D'=PZ'$ on the real
segment and $xZ(s_x)\le pT=1$, so $F_x(s_x)>-1.001$.
On a bank at height $|Y|\ge Y_0$, the slit note gives
$\Re D(1/2+iY)\le\log|Z(1/2+iY)-i\,\mathrm{sgn}(Y)|\le-\log |Y|$
from its midline formula. Thus $\Re F_x<-1.30$ there using
$\Re Z>0$. If the shifted line is itself the midline, one takes
the bank on the side of the original contour, by a one-sided limit.
Shrinking tip arcs contribute zero since $U$ is bounded. The Gaussian
window dominates the tails for fixed $m$.

In the reconstruction shift, using $s_x\pm1/m$ (clipped at $1$)
costs $O(1/m)$ in the phase on $|y|\le1$ by the derivative bounds.
At larger heights one may compare just the unperturbed phase at
the two abscissae, at a cost of $O(1/m)$ using $D',Z'$ bounded.
The same $1.3\cdot10^{-5}$ perturbation allowance, plus $O(1/m)$
for the rational and linear terms, still leaves a positive uniform
gap. No bound on $U'$ near slit tips is needed.

## Improved conversion for this slit

Under the input (1) of the slit note one can take
$$
 \rho=\sqrt b,\qquad
 \lambda=8\rho,\qquad \eta=100\rho,\qquad
 q_0=p(1-(1-\eta)b)
$$
to exclude $q\ge q_0$. Here $\rho<1.415\cdot10^{-5}$. The cutoff
is $x_*=X(1)$. The right-line high-energy exponent is at most
$-b^{3/2}+o(1)$ as above. The exponent on the banks for $H$ is
at most $-4b^{3/2}+o(1)$ by the linear term in $h$ and the slit
note's packet and midline inequalities (1)–(2).

For the left line, use the third-derivative estimate on $J_t$ from
the slit proof to obtain $J_d(y)\le(2+20000 b)b^2$ by Taylor's
formula. For $|y|\le.3\rho$ the bound on $U''$ gives
$$
 \Re U(-d+iy)\le (-2+80(2b+.3\rho))b^2\le(-2+25\rho)b^2.
$$
Expanding the real part of $Z$ as in the
[Poisson conversion](poisson.md) gives
$q_0 a_d(y)\ge1+\xi-13 y^2$ with $\xi=(1+\eta-60b)b$,
$b\le\xi\le1.002b$. The tangent argument there gives
$I_+(q_0 a_d(y))\ge(.5+\eta-61b)b^2-14by^2$ also in this range,
since $(.5+\eta)1.002<1$ and $13\cdot1.002<14$.
The rational term costs at most $-60by^2$ in the exponent.
For larger heights the same term costs at most $-5.4b^2$ and
$\Re U\le0$. Thus the left-edge exponent is at most
$$
 C=(-.5-74\rho)b^2,
$$
since $20061\rho<1$.

At the zero saddle $s_0=X^{-1}(0)\in(-d,0)$, use $U(0)=0$,
$U'(0)=b$, $|U''|\le40b$, and $|D'''|\le88$ to get
$$
 F(s_0)\ge s_0^2/2+b s_0-68\rho b(s_0+2b)-200 b^3
 \ge(-.5-68\rho-2512 b)b^2
 \ge(-.5-69\rho)b^2>C .
$$
Here $F'(0)>0$ follows directly from $h'(0)\ge(1-68\rho)b$.
The tilted reconstruction of the slit proof now applies with the
new positive minimum curvature $b/10$ and this strict exponent margin
for each fixed $b$. The upward abscissa $s_x+1/m$ when $s_x\ge u$
is clipped at 1 as in [the endpoint estimate](poisson.md).
The central contour shift of the slit proof suffices. Finally
$q_0 Z(1+b)\ge1+\eta b-14b^2>1$, giving the contradiction.

For example, the [unit-circle packet input at $D=3.96$](../a04/packets.md)
requires $q\ge.6366$ and works with $Y_0=4.0222$,
since $Y_0-1/(4Y_0)>3.96$. Using the finite-set normalization and
packing conversion of [Astra 14](../a14/packing.md) yields the
asymptotic gain
$$
 \frac{(1-100\sqrt b)b}{2\log 2}>1.5239\cdot10^{-11}
$$
in bits per dimension over $\tfrac12\log_2(2\pi/e)$, conditional on
the cited inputs. The elementary two-copy threshold $2+\sqrt5$ with
$Y_0=4.2943$ instead gives $2.7579\cdot10^{-12}$. These examples
do not assert an effective threshold dimension.
