# A harmonic interpolation down to height 7.4

The unit-circle part of `../lead/exponent/arc.md` is correct, including the two-copy comparison, the constants and the threshold $2+\sqrt5$. Its initial version used a half-strip starting at 4.4 and a sine barrier at frequency 6. Here the exact Dirichlet solution for quadratic left data gives a stronger estimate. The two-copy proof is needed only on the unit circle.

Put $X=4.295$, $w=x+iy$, $x\ge X$, $0\le y\le1/2$, and $z=i+1/w=a+ib$. Then $a=x/|w|^2$. The top edge has $b/a=x-1/(4x)>2+\sqrt5$. For finite sets let $P(z)=S(z)/(2MN)$, or take $P(z)=E_z(u)/((200m+30)M\|u\|_2^2)$ as in [weighted.md](weighted.md). In either case
$$
 |w|^{-m}|P(z)|\le1
$$
on the horizontal edges, by the real bound on the bottom and the packet bound on top. On the left this modulus is $\le\exp(my^2/(2X^2))$ by the real bound.

Use the harmonic majorant
$$
 h(x,y)=\sum_{k=1}^\infty b_k r^k\sin(2\pi k y),
 \quad r=e^{-2\pi(x-X)},\qquad
 b_k=\frac{2}{X^2}\int_0^{1/2} v^2\sin(2\pi k v)\,dv .
$$
For $x>X$ this is the Poisson extension of the bounded, period-one odd function with values $v^2/(2X^2)$ on $0<v<1/2$ under the exponential map. It has the stated left values away from the top corner and vanishes on the horizontal lines. It is nonnegative for $0\le y\le1/2$, since the circle Poisson kernel at $y-v$ exceeds or equals that at $y+v$ when $0\le y,v\le1/2$. Apply the subharmonic maximum principle to $m^{-1}\log(|w|^{-m}|P(z)|)-h(x,y)$. At the top corner the upper limit is nonpositive by continuity of the original modulus and the nonnegativity of $h$. At the far right the original modulus goes to zero uniformly since $P$ is a fixed finite sum and $m>0$. Hence
$$
 |w|^{-m}|P(z)|\le e^{mh(x,y)}.
$$

Integration by parts gives $2\pi b_1=(1-4/\pi^2)/(2X^2)<.0162$ and $2\pi k|b_k|\le 1/(2X^2)<.028$ for all $k$. Therefore whenever $x\ge7.39$,
$$
 0\le h(x,y)\le y r\left(.0162+.028\frac{r}{1-r}\right)<.0163\, y r\qquad(y>0).
$$

For $7.4\le Y\le9.8$ and $|z-Z(1+iY)|\le10^{-17}$ set $d=1-b$ and $R=a^2+d^2$, giving $x=a/R$ and $y=d/R$. The explicit formula $1-\tanh(\pi Y/2)=2/(e^{\pi Y}+1)$ gives
$$
 1.99e^{-\pi Y}<d<2.01e^{-\pi Y},\qquad
 .1<a<.136,\qquad R<.019,\quad x\ge Y-.001,\quad 0<y<1/2 .
$$
For example $1/a\ge Y/(1+10^{-17}Y)$ and $1/a-x=d^2/(aR)<10^{-14}$. Thus
$$
 \frac{h(x,y)}{d^2/(2R)}
  \le \frac{.0326}{1.99}e^{\pi(2X+.002-Y)}
  <.70.
$$
Since $\log(a|w|)=\frac12\log(1-d^2/R)\le -d^2/(2R)$, this proves
$$
  a^m|P(z)|\le\exp(-.15m d^2/R)\le \exp(-5\cdot10^{-26} m).
$$
Indeed $d>8\cdot10^{-14}$ throughout. Conjugation handles negative heights. In exactly the same way, the subwindow $7.4\le Y\le8$ gives $d>2.4\cdot10^{-11}$ and a rate $4\cdot10^{-21}$.

By the enlarged-gap dichotomy of Tanaka and the fixed-gap exclusion of Peng–Wu, $q\ge p-10^{-29}$ forces $M\le e^{10^{-27}m}$ for all sufficiently large $m$. Absorb polynomial factors, transfer to periodic families by finite box averaging if needed, and subtract the diagonal at cost $.136^m$. This gives a rate of $10^{-26}$ for $a^m|f(z)|$ on the full window, and $10^{-21}$ on the subwindow.

## Audit of the first lead draft

The elementary barrier $\sin(6y)e^{6(4.4-x)}/8$ also works as written. In particular $6\exp(6\cdot4.41+(\pi-6)10.5)<1$ and $3e^{-26\pi}/(8\cdot.011)>10^{-35}$. The normalization and finite-to-periodic transfer match Tanaka's arguments. The proof does not need padding when the Gaussian transform and half-strip power are taken with $m=n/2$ and the branch real on the positive axis.
