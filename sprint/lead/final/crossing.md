# Two length scales on the displaced boundary

Use [the effective crossing proof](../../a55/crossing.md) and its [detour version](../../a55/detour.md) with the same hypotheses on the packet and tilt at the new gap, and suppose
$$
 m\ge10^{16},\qquad 3.1\cdot10^{-6}<b<3.3\cdot10^{-6}.
$$
The conclusions hold with
$$
 \rho=\sqrt b,\quad \tau=mb^2,\quad
 \eta=2.41\rho+112b+\frac{3.35+\frac12\log\tau}{\tau},\quad
 q_0=\frac2\pi(1-(1-\eta)b).
$$
Indeed $0<\eta<.005$ since $\rho<.00182$ and $\tau\ge96100$ in the decreasing term. See [cert.py](cert.py) for the value used here.

## Modified tilt

Keep $d=2b$, $z=w+d$ and use
$$
 h=U-1.25\rho b z-b^2\left(1.03\frac z{\rho+z}+4\frac z{32\rho+z}\right).
$$
The rational part has nonpositive real part in the strip and its real part decreases with absolute height at fixed real coordinate. Its first three derivative bounds are $1.16\rho b,4b,7\rho$, since the constants required at order $j$ are $j!(1.03+4/32^j)$. In particular the linear and rational parts together cost at most $2.41\rho b$ in the first derivative. The [descent calculation](../../a41/slit.md#tilt-estimates-and-assembly) applies directly. For clarity, $|h'|\le1.01b$ on the real segment follows from the first bound on the full strip, and the curvature estimate uses only $|h''|\le10b$ there. The optional smaller first derivative estimate for the rational part when $s\ge1/2$ is unnecessary. The rational part is bounded by $5.03 b^2$ in modulus, within the original $5.1 b^2$ bound.

As in the crossing proof $-1.01b<s_0<-.98b$. For $s_0\le s\le0$,
$$
 F(s)\ge \tfrac12s^2+bs-2.41\rho b(s+2b)-\tfrac{88}6(1.01b)^3.
$$
Completing the square gives $F(s_0)\ge(-.5-2.41\rho-22b)b^2$.


## Left edge

We prove the same upper exponent $C=(-.5-\eta+90b)b^2$ on the left. There the rational cost in units of $b^2$ is
$$
 R(t)=t\left(\frac{1.03}{1+t}+\frac4{1024+t}\right),\qquad t=y^2/b .
$$
We must upper bound $J_d(y)+\Re U(-d+iy)-b^2R(t)-I_+(q_0 a_d(y))$ by $C$, in the notation of [the low slit calculation](../exponent/low.md#the-displaced-boundary).

* For $|y|\ge.07$, use $t\ge1480$, $R(t)>3$, $\Re U\le0$ and $J_d\le(2+20000b)b^2$.
* For $.01\le |y|\le.07$, use $R(30)>.99$. On this rectangle $|U'''|<32b$ follows from the bound $|U'|\le3b$ on circles of radius $.44$. Oddness and integration from the imaginary axis give $\Re U\le(-2+32(d^2+y^2))b^2$. Thus $J_d+\Re U\le.23 b^2$.
* For $|y|\le.01$ and $t\ge1.12$, the crossing estimate $J_d+\Re U\le.01 b^2$ suffices since $R(1.12)>.53$.

For $t\le1.12$ the crossing proof gives $J_d+\Re U\le86 b^3$ and $q_0 a_d\ge1+b(1+\eta-2b-.84t)$. Write $v=1+\eta-.84t$. Then $2b<v\le1.005$ and
$$
 \frac{I_+(q_0 a_d)}{b^2}\ge\frac{(v-2b)^2}{2(1+bv)}
 \ge \tfrac12v^2-4b
 \ge .5+\eta-.845t+.3528t^2-4b .
$$
The second step loses at most $(2v+v^3/2)b$. But $(.845-.3528t)(1+t)\le.845+.4922^2/(4\cdot.3528)<1.03$, so $R(t)\ge.845t-.3528t^2$. This gives the asserted $C$.

All other edges have the original linear penalty, and the kernel, vertical drop and reconstruction estimates in the crossing proof use the same or weaker derivative bounds. In particular $C-F(s_0)\le-(3.35+\frac12\log\tau)b^2/\tau$, and the final contradiction $28e^{-3.35}<.99$ is unchanged. $\square$

