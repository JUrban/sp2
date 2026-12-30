# Hyperbolic version on the Fourier side

05:04 UTC. At $iy$ write $U=(a+b)/2$, $V=c/2$, $R=\sqrt{ab}$, $v=V/R=\sinh\alpha$, $t=U/R=\cosh\alpha$, with $\alpha=-\ell/2$. Again $D_y\alpha=V$. Put $p=-D_y\log V=(E-2U)/3$. This time
\[
 X=RA/(2V^4),\quad Y=B/(24V^4),\quad
 A=v-5v^3/3+(2v^2-1)t\alpha,\quad B=(3+2v^2)\alpha-3vt.
\]
We have $B'=4v(t\alpha-v)>0$, $C=v B'$,
\[
  Z/X=(C+4p B/R)/(12A),\quad
  2A-C=2(v+v^3/3-t\alpha)>0,\quad
  (C-4tB-A/3)'=-7vB.
\]
The middle difference has derivative $2v(vt-\alpha)>0$. Thus $A>0$ and $Z/X<1/6$ by $p<0$. For $y\ge1$, $E\ge 9/10$, $U\le 11/10$ so $p/R\ge-5t/12$. Then $C-5tB/3-A/3>0$ since its derivative is $(7/3)(t B'-2vB)=(14/3)v(vt-\alpha)>0$. For $y\le1$, $E/U\ge-1+y$ by theta inversion, $x=h(iy)\le y/2$ by its derivative and value at one. Then $p/R+t\ge y/3$ whereas $t-1\le x/8\le y/16$. Use $\int_0^\alpha v B\le(t-1)B$ to finish the lower bound. Thus $1/36<Z/X<1/6$ pointwise.

For $s>1$ this gives the desired Laplace inequalities. For $s<1$ it suffices to show positivity of $(13X-54Z)$ and $(36Z-X)$ after subtraction of their growing terms. The latter can be replaced by the sharper $6Z-X$ if it works. Their continued pole terms are strictly positive. A convenient interpretation of the pole term is the ordinary Laplace integral of the negative of the subtracted term on the negative half-line. For $(13X-54Z)$ and $(36Z-X)$ the growing terms are negative until $q\le 1/39$ and $q\le1/125$ respectively. Try a short analytic majorization there.
