# Analytic signs of the physical matrix

05:03 UTC. At $w=1/2+iy$ write $b(w)=U+iV$, $R=|b(w)|$, $v=V/R=\sin\alpha$, $t=-U/R=\cos\alpha$, so $\alpha=\pi-\arg b(w)\in(0,\pi)$. Here $U$ is the real part at $w$, replacing the previous variable at $w'$. Duplication gives
\[
 R=b(2iy),\quad U=c(2iy)-a(2iy),\quad V=2\sqrt{a(2iy)c(2iy)}.
\]
Write $D_y=\pi^{-1}d/dy$. Then $D_y\alpha=V$ by the logarithmic derivative. Also $p=-D_y\log V=(2E(2iy)+U)/3$, $E(iy)=-D_y\log(abc)(iy)$. For $y\ge1/2$, $0\le U< R$, $1\le R\le3/2$, $0.9\le E\le1$ and $U\le1$ by products. Thus $1/2\le p\le1$. For $y\le1/2$ use $Y=1/(4y)$ and
\[
 (R,U,p)(y)=(R,-U,8y/\pi-p)(Y)/(4y^2),
\]
where the $8y/\pi$ is evaluated at the original $y$. Then $p/R<1$ and $p\ge U$ since $p(Y)-U(Y)\le1-U(Y)\le25\exp(-2\pi Y)\le 50y\exp(-\pi)<8y/\pi$.

Now the cancellation at $U=0$ gives
\[
 X_p=R A/(2 V^4),\quad Y_p=B/(24 V^4),\quad
 A=v+5v^3/3-(1+2v^2)t\alpha,\quad B=(3-2v^2)\alpha-3vt.
\]
Here $B'=4v(v-\alpha t)>0$ with prime denoting $d/d\alpha$. The kernel ratio is $(C+4p B/R)/(12 A)$ with $C=v B'$. Upper bound by one follows from
\[
 12 A-C-4B=4(1+t)G,\quad G=(7-4t)v+(5t^2-7t-1)\alpha,\quad G'=v(3v+\alpha(7-10t))>0.
\]
For $t\ge0$, $p/R\ge-t$ so the lower bound by $1/36$ follows from $(C-4tB-A/3)'=7vB>0$. For $t\le0$, $p/R\ge1/3$ and $A/B\le 8/(3\alpha)+3/(2\sqrt2)<4$. This proves both inequalities pointwise. $A>0$ follows separately from the contact proof or the upper inequality. At the ends the kernel ratio tends to $1/36$ and one respectively.
