# Finite slit transfer for the Laguerre packet

Use the [Laguerre packet estimate](../a42/laguerre.md) and its constants. The following table gives strict gains in bits per dimension over $\frac12\log_2(2\pi/e)$ for **all** $n=2m\ge2\cdot10^{24}$ in the unrestricted sphere packing problem.

| spherical bound | $D_{\rm pkt}$ | $Y_0$ | $c$ | gain |
|---|---:|---:|---:|---:|
| three rows and one row | 2.1215 | 2.22379 | .31348 | $1.2034\cdot10^{-6}$ |
| classical only | 2.135 | 2.23694 | .31362 | $1.1085\cdot10^{-6}$ |

Use the [lowered slit proof](low.md) with the following replacements, verified by [laguerre.py](laguerre.py) with [output](laguerre.log). In both rows
$$
 A=\cosh(\pi Y_0),\qquad b=\frac{\pi c}{2A^2},\qquad
 \rho=\sqrt b,\qquad \eta=.009,\qquad q_0=\frac2\pi(1-(1-\eta)b).
$$
The real Gaussian operator bound in that proof applies with these parameters, and the gain is at least $(1-\eta)b/(2\log 2)$. The proof uses the same polynomial dual envelope and involves no limiting error.

The checks give $q_0>.6366$, $A>540$, $c/A<.00059$, $1.54\cdot10^{-6}<b<1.69\cdot10^{-6}$ and $.00124<\rho<.0013$. The [midline formula](slit.md#the-unit-circle) gives the quoted packet ratio at $Y_0$ with strict inequality. Indeed $x=(Y+t/2)/(1-2Yt)$, $t=e^{-\pi Y}$, has derivative numerator $1-(\pi/2+2\pi Y^2)t+t^2>0$ for $Y\ge2.22$. The bank margin $L(Y)\cosh(\pi Y)>c+3\cdot10^{-6}$ still holds. Subtracting the diagonal costs at most 1, so the bank estimate now has prefactor 11. Keep the same linear penalty in $h$ and change its rational term to
$$
 -5.2b^2\frac{z}{1.55\rho+z},\qquad z=w+2b.
$$
The first three derivative bounds for this term become $5.2\rho b/1.55$, $5b$ and $.012$. All local derivative bounds for $U$ persist by substituting $A>540$ into their proof. In particular $|h'|\le1.01b$, $|h''|\le11b$ on the real segment.

## Left edge

The displaced-edge proof applies at $d=2b<4\cdot10^{-6}$ because $8d<.000032$ and $5d<.00002$ in the two lower bounds for $a_t$. Thus $J_d\le(2+20000b)b^2$ and the estimates on $\Re Z$ persist. At $|y|\ge1.55\rho$ the penalty is at least $2.6b^2$, giving $C=-.508b^2$ with room to spare. For smaller $|y|$ the corresponding points near 1 have distance below $.0021$ and $|Z''|<3.22$. The third derivative bound 304 for $J$ persists, since
$$
 88+300/1.5+3\cdot2\cdot3.22/1.5^2+2(2/1.5)^3<304 .
$$
Consequently $J_d+\Re U\le.0008b^2$ as $406b+24(4b^2+1.55^2 b)<.0008$. The tangent argument with the same $\xi=(1+\eta-60b)b$ now gives
$$
 q_0 a_d(y)\ge1+\xi-1.026y^2,\qquad
 I_+(q_0 a_d(y))\ge.5089b^2-\frac{5.2}{2\cdot1.55^2}by^2
$$
by $p\cdot3.22/2<1.026$ and $1.026(1+\eta)<5.2/(2\cdot1.55^2)$. The rational term again supplies the penalty. This proves $|H/W|\le e^{mC}$ throughout the left edge. For the real minimum use $\kappa=(2.2+5.2/1.55)\rho$ and the same Taylor argument to get
$$
 F(s_0)\ge(-.5-\kappa-\kappa^2/2-200b)b^2>-.5076b^2.
$$

## Shorter rectangle

To compensate for the larger tilt, use the harmonic comparisons of [the descent proof](../a12/descent.md#elementary-bounds) twice. First, for $0\le s\le1$ compare on $|y|\le1.5$ with
$$
 .05\cos(\pi y/3)\cosh(\pi(s-.5)/3)/\cosh(\pi/6)
$$
using $p/(1+1.5^2)^2>.05$ and $T/\cosh^2(1.5T)>.05$ on the edges. This gives $\Re Z'(s+iy)\ge.02$ up to height 1. Hence $H_0'(y)\ge.008v y$ there by the same estimate $\Im P(s+iy)\ge.4vy$. The negative $s$ range follows from the same comparison to $s=0$ as before. The perturbation costs at most $(1101+154)bvy<.0022vy$, so the derivative and drop bounds needed for short heights hold, including the sharper local $.1v y^2$ drop on $|y|\le.001$.

Second, integrate the entire height-one barrier of [the lowered slit proof](low.md#descent-on-the-shorter-rectangle) for $0\le s\le1$. This gives
$$
 H_0(1)\ge \frac{.4\cdot.159v}{\cosh(\pi/4)}
 \int_0^1 y\cos(\pi y/2)\,dy
 =\frac{.4\cdot.159v}{\cosh(\pi/4)}(2/\pi-4/\pi^2)>.011v
$$
for $v>0$. Use monotonicity on $y\ge1$. With the same independent bounds for $v\le.07$ or $s<0$, the cost $.00059+13b$ still leaves $.0003v$ everywhere.

Take height $2.1$ in all central shifts. On the real segment $F_x(s)>-.55$ as before. For $|y|\ge2.1$ the new bound is
$$
 \Re F_x(w)\le-\log(2.1)+1.001\frac{2.33\pi}{\sinh(2.1\pi)}+.00059<-.72 .
$$
Thus the required $.13$ margin persists and the radius $.1$ disks used for the central derivative bound still miss the slits since $Y_0>2.2$.

## Conversion

With $x_*=X(1-.6\rho)$ we have
$$
 0<p-x_*\le\left(.55\cdot.6^2+\frac{1.01}{T-38\cdot.6\rho}\right)b<.86b,\qquad
 \frac{4\sqrt3}{3}(.86b)^{3/2}<2b^{3/2}.
$$
Hence the right-hand tail and diagonal estimates hold unchanged. The local saddle bounds continue to hold with $|h''|\le11b$, $|F_x'''|\le400$ and $mv^3>4\cdot10^{14}$. The central shifts use exactly the same proof at height $2.1$. The reconstruction therefore applies using $F(s_0)-C>.0004b^2$ and $.0004mb^2>5\log m$. The last real gap inequality holds since $\eta>14b$. This proves both asserted gains.
