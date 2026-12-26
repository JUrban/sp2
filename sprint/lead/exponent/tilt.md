# A rational tilt with a bounded positive window

Let $T=\pi/2$, $B=10^8$, $u=\sin(Tw)$ and $C=\cos(Tw)$. Put
$$
 \phi(u)=(1+u/B)^{-3}-\frac35(1+u/(.3B))^{-3},\qquad
 \psi(w)=\frac5T\left[uC\phi(u)+\frac15\left(\frac C{1+u}-1\right)\right].
$$
The tilt follows the boundary design of [Tanaka](https://hexagonmath.org/pdf/2612.05232v1), with a rational profile on the sine image of the strip. Its useful properties are
$$
 \psi(0)=0,\quad\psi'(0)=1,\quad \Re\psi(1+iy)=-1/T,
$$
$$
 \Re\psi(iy)\le-.15\min(y^2,1)\qquad (|y|\notin[10.5,13]).
$$
It is real symmetric, holomorphic and bounded in modulus by $10^{20}$ on $-.05\le\Re w\le1.05$. Derivatives of orders one through three are bounded by $10^{28}$ on $-.01\le\Re w\le1.01$, and by $10^{10}$ there for $|\Im w|\le 2$.

Indeed the right-edge identity follows because $u$ is real positive and $C$ imaginary. At zero the derivative is $5(\phi(0)-1/5)=1$. On the imaginary axis put $t=\sinh(Ty)$, $X=t/B$, $C=\sqrt{1+t^2}$ and $H(X)=(3-X^2)/(1+X^2)^3$. Then
$$
 \frac T5\Re\psi(iy)=\frac{t^2 C}{B}[H(X)-2H(X/.3)]+\frac15(1/C-1).
$$
For $|X|\le.1$ the first $H$ is at most 3 while the second exceeds 2. For $|X|\ge 2$ one has $-H(X)\ge (16/125)|X|^{-4}$ while $-2H(X/.3)\le2(.3)^4|X|^{-4}$. These two ranges include respectively $|y|\le10.5$ and $|y|\ge13$. Finally $C\ge1+y^2$ and $1/T>.6$, so the stated negative bound follows.

On the enlarged strip $\Re u\ge-.08\sqrt{1+|u|^2}$ by the sine addition formula, since $\cosh(T\Im w)\le\sqrt{1+|u|^2}$. Consequently for each $b\ge1$ we have $|1+u/b|\ge.9\sqrt{1+|u|^2/b^2}$. Also $|C|\le\sqrt{1+|u|^2}$. Thus $|uC/(1+u/b)^3|\le b^2/.9^3$, giving the global bound, and for $|\Im w|\le 2.04$ we have $|u|,|C|\le13$, yielding $|\psi|\le2000$. The derivative bounds follow by Cauchy's estimate with radius $.04$.
