# A finite exponent bound with a localized contour window

Use the [effective slit theorem](../../a15/slit.md) and its notation. A rational factor in the window localizes the contributions on the left while preserving the scale of the saddle. This lowers the dimension threshold. All dimensions below are integers. No limiting remainder is used.

**Theorem.** For $n=2m\ge 2\cdot10^{24}$ put
$$
 Y_0=4.0222,\quad b=\frac{.318\pi}{2\cosh^2(\pi Y_0)},\quad
 \rho=\sqrt b,\quad \tau=mb^2,\quad
 \eta=71\rho+\frac{17+\frac12\log\tau}{\tau},\quad
 q_0=\frac2\pi(1-(1-\eta)b).
$$
For any finite $r$-separated family of points in $\mathbb R^n$, all real weights and $t>0$,
$$
 \sum_{i\ne j}u_i u_j e^{-\pi t\|X_i-X_j\|^2}\le
 \left(\frac{m q_0}{\pi r^2 t}\right)^m\sum_i u_i^2 .
$$
Consequently the unrestricted packing density satisfies
$$
 -\frac{\log_2\Delta_n}{n}\ \ge\ \frac12\log_2(2\pi/e)+\frac{(1-\eta)b}{2\log 2}.
$$
The added term exceeds $1.45\cdot10^{-11}$ throughout, and $1.5239\cdot10^{-11}$ from $n=10^{27}$ onward.

## Inputs and parameters

Here $2.11357\cdot10^{-11}<b<2.11358\cdot10^{-11}$, $4.59\cdot10^{-6}<\rho<4.6\cdot10^{-6}$, $\tau>446$ and $71\rho<\eta<.046$. The increment increases with dimension since $\eta$ decreases.

Normalize jointly over the Gaussian scale and weights as in [the finite proof](../../a15/slit.md#normalization-and-packets), and suppose the new gap $q\ge q_0$. We have the uniform packet estimate (3) there since $m\ge10^{24}$ and $q>.6366$. Put $d=2b$, $\lambda=8\rho$ and use the analytic tilt $h$, $F=D+h$, $F_x=F-xZ$ and $X=F'/Z'$ of [the endpoint estimate](../../a12/slit.md). Use the same cutoff $x_*=X(1-\rho)$ as in the finite proof. Replace the window and write
$$
 W(w)=e^{w^2}\left(\frac b{w+3b}\right)^2,\quad
 H(w)=W(w)e^{m(D(1-w)+h(w))}f(Z(1-w)).
$$
The pole of the new window is outside the cut strip. In it the rational factor has modulus at most one. All contour shifts, notch limits and crossing identities still hold for the same reasons. In particular
$$
 H(w)=W(w)\big[e^{mF(w)}G(Z(w))-e^{m(D(1-w)+h(w))}\big].
$$

We summarize the estimates used from the [slit](../../a14/slit.md), [endpoint](../../a12/slit.md) and [finite](../../a15/slit.md) proofs. They use no condition on $m b^{5/2}$ at this stage.

* $X$ increases strictly on $[-2b,1-\rho]$, $s_0=X^{-1}(0)\in(-1.5b,0)$ and $F(s_0)\ge(-.5-69\rho)b^2$.
* For $0\le x\le x_*$, $s=X^{-1}(x)$, $v=1-s\ge\rho$, $F_x(s)>-1.01$, and for $|y|\le3.5$,
$$
 F_x(s)-\Re F_x(s+iy)\ge \frac v{2000}\min(y^2,1).
$$
For $|y|\le.001$ the drop is at least $.1v y^2$, $|F_x'''(s+iy)|\le400$ and $.1\le a:=F_x''(s)/(2v)\le220$. These are the local derivative estimates in the finite proof, before estimating any integrals. On the central rectangle $|F_x'|\le16$. For $|y|\ge3.5$ throughout the strip, $\Re F_x<-1.14$.
* On the four banks, $|H/W|\le m^2e^{-4m b^{3/2}}$. On the right edge, the part of $H/W$ from $x>x_*$ and the subtracted term together cost at most $(m^2+3)e^{-m b^{3/2}}$ in absolute values by the [polynomial envelope](../../a15/README.md). These estimates are independent of $\eta$ given the packet hypothesis.

## Sharpening the left edge

We claim $|H/W|\le e^{mC}$ on the left with
$$
 C=(-.5-\eta+\rho)b^2,\qquad
 F(s_0)-C\ge(\eta-70\rho)b^2 .
$$
Use $J_d(y)\le(2+20000 b)b^2$ from the slit argument. For $|y|\ge.3\rho$ the penalty from the rational term of $h$ is at least $5.4 b^2$ while $\Re U\le0$, in the notation of the endpoint estimate. For $|y|\le.3\rho$, $U$ is odd near 0 and $|U'''|\le4000b$ there by the endpoint proof. Hence throughout $-2b\le s\le0$ at these heights
$$
 |U'(s+iy)-b|\le 2000 b|s+iy|^2\le200 b^2,\qquad
 \Re U(-2b+iy)\le-2b^2+400b^3,
$$
by $\Re U(iy)=0$.
Write $a_d=\Re Z(1+d+iy)$, $\xi=(1+\eta-60 b)b$. The Taylor estimates of the endpoint proof give $q_0 a_d\ge1+\xi-13 y^2$. The tangent inequality at $1+\xi$ gives
$$
 I_+(q_0 a_d)\ge(.5+\eta-62b)b^2-14b y^2
$$
since $b\le\xi\le1.046 b$, $I_+(1+\xi)\ge\xi^2/(2(1+\xi))$ and $13\cdot1.046<14$. The penalty from the rational term is at least $60by^2$. These bounds prove the claim since $20462 b<\rho$.

The following consequence controls the cost of the new window:
$$
 \frac{e^{-m F(s)}}{W(s)}\le 100\,e^{-mF(s_0)}
 \qquad(-2b\le s\le1-\rho).
 \tag{1}
$$
For $s\le0$ this follows immediately. For $0\le s\le1/2$, the endpoint estimate gives $Z'X'\ge(1-s)/1000$. Since $1/2\le Z'\le2$, $X(0)>0$, we have $F'(s)=Z'(s)X(s)\ge s/8000$. Thus $F(s)-F(s_0)\ge s^2/16000$. Setting $r=s/b$, it suffices to bound
$$
 (3+r)^2e^{-\tau r^2/16000}\le 18+32000/(e\tau)<100.
$$
For larger $s$ use $F(s)\ge F(1/2)$ and $W(s)\ge b^2/4$.
