# A shorter displacement for the largest dimensions

**Theorem.** For $n\ge10^{16}$ set $m=n/2$, $\rho=\sqrt b$ and $\tau=mb^2$ using the [polynomial tilt](README.md). Then
$$
 -\frac{\log_2\Delta_n}n\ \ge\
 \frac{\log(2\pi)-1+b(1-\eta)}{2\log 2},\qquad
 \eta=.816\rho+10\left(.84b+\frac{3.35+\frac12\log\tau}{\tau}\right).
$$
In particular $\Delta_n<2^{-.604402888 n}$ for every $n\ge10^{18}$. Here is the full set of verified thresholds. Each rate applies strictly from the indicated dimension onwards.

| Minimum dimension | Rate |
|---:|---:|
| $10^{16}$ | .60440288415 |
| $2\cdot10^{16}$ | .60440288602 |
| $5\cdot10^{16}$ | .60440288719 |
| $10^{17}$ | .60440288760 |
| $10^{18}$ | .604402888 |
| $2\cdot10^{20}$ | .604402888049 |

**Proof.** Use the [earlier onset calculation](threshold.md) with the following changes. We move the left boundary from $-2b$ to $-1.1b$, leaving the reconstruction window $W$ fixed. The smaller displacement saves on the first derivative of the tilt, provided we keep the quadratic term in the estimate of the real gap. We check the cost of the closer reconstruction pole at the end. See the [directed checks](near.py) and [output](near.log). The [integer interval check](rate_check.py) separately recomputes both new rate tables using the raw weights, including the comparison of the two exponents in the final contradiction for the short displacement.

## The perturbation and real minimum

Here $\tau>52900$ and $2b<\eta<.0032$. Keep $q_0=p(1-(1-\eta)b)$ and put $d=1.1b$, $z=w+d$. Use
$$
 h=U-.75\rho b z-b^2\left(.014\frac z{\sqrt{.1}\rho+z}
                       +4.9\frac z{230\rho+z}\right).
$$
As before the two fractions have nonnegative real parts, nondecreasing with absolute height at fixed real coordinate. The rational term costs at most $4.914 b^2$ in modulus and $.066\rho b,4b,7\rho$ for derivatives of orders one through three. Thus for $\kappa=.816\rho$, the first derivative of the full correction has modulus at most $\kappa b$, and $|h'|<1.002b$ on the real segment.

The earlier root tests still give $-1.01b<s_0<-.98b$, inside the new strip. Since $D'''(0)=2-\pi^2/3$ and $|D^{(4)}|\le657$, the third derivative is negative on $[s_0,0]$. Consequently
$$
 F(s_0)\ge s_0^2/2+b s_0-\kappa b(s_0+1.1b)
 \ge(-.5-.1\kappa-\kappa^2/2)b^2 .
$$
We will prove the left edge estimate with
$$
 C=(-.5-.1\eta-\eta^2/2+.84b)b^2,
 \quad R(t)=t\left(\frac{.014}{.1+t}+\frac{4.9}{52900+t}\right),
 \quad t=y^2/b .
$$

## Tilt on the imaginary axis

We first show $\Re U'(iy)\ge b$ for $|y|\le.25$. Use the same odd analytic $H$ as in the earlier onset proof. For $v=i\sinh(\pi y)/A$ we have $|v|<.003$. The coefficient bound $|[v^j]H|\le2/.4^j$ gives, with $q=(.003/.4)^2$,
$$
 \left|\frac{H'(v)}{H'(0)}-1\right|
 \le\frac{2(3-q)}{.4^3(1-q)^2\cdot.55}|v|^2<1000|v|^2
$$
for $v\ne0$, with equality to zero at zero. Since $\cosh(\pi y)<2$, we have $\cosh(\pi y)-1\ge\sinh^2(\pi y)/3$. This dominates $1000|v|^2\cosh(\pi y)$ as $A>409$. The chain rule proves the assertion. Along the horizontal segment of length $d$, the Cauchy bound $|U'''|\le96b$ follows on circles of radius $.25$ from $|U'|\le3b$. The horizontal Taylor bound is therefore
$$
 \Re U(-d+iy)\le-1.1b^2+96bd^3/6\le(-1.1+.001b)b^2 .
$$

## The displaced boundary

We need $J_d+\Re U-b^2R(t)-I_+(q_0a_d)\le C$ in the earlier notation. It suffices away from the origin to prove the upper bound $-.5004b^2$. The [general third derivative bound](../../a14/slit.md#the-displaced-edge) gives $J_d\le d^2/2+15000d^3/6<.616b^2$. Thus the following estimates suffice.

* At $|y|\ge.25$ use $R(19000)>1.2$ and $\Re U\le0$.
* For $.01\le|y|\le.25$ use $R(30)>.0166$ and the new tilt estimate.
* For $|y|\le.01$ and $t\ge.11$ use the [local bound](../exponent/low.md#the-displaced-boundary) $J_d\le d^2/2+310d^3/6<.606b^2$, $R(.11)>.007$ and the same tilt estimate.

It remains to consider $t\le.11$. The distance from $1+r+iy$ to $1$ is less than $.0006$ for $0\le r\le d$. With $a=a_r$, Taylor bounds from the previous proof give
$$
 1.56<a<1.58,\quad 1.54<a'<1.60,\quad |a''|<2.61,\quad
 a'''\ge2T^3-2813\cdot.0006,\qquad |D'''|<3.7.
$$
Indeed $|Z''|\le38$ suffices for $a'$, $|Z'|\le2$ for $a$, and $|Z'''|<18$ for $a''$. Hence
$$
 \partial_r^3J_r\le3.7-\frac{2T^3-2813\cdot.0006}{1.58}
      +\frac{3\cdot1.60\cdot2.61}{1.56^2}
      -2(1.54/1.58)^3<3.16 .
$$
Thus $J_d\le(.605+.702b)b^2$. The previous vertical estimate $\Re Z''(1+d+iy)<2.63$ and $Z(1+d)\ge T(1+d)$ imply
$$
 q_0 a_d\ge1+b(V-1.1b),\qquad V=.1+\eta-.84t,\qquad 1.1b<V<.1032 .
$$
Consequently
$$
 \begin{aligned}
 I_+(q_0a_d)/b^2&\ge\frac{(V-1.1b)^2}{2(1+bV)}\ge V^2/2-.115b\\
 &\ge .005+.1\eta+\eta^2/2-.087t+.3528t^2-.115b .
 \end{aligned}
$$
This uses $1.1V+V^3/2<.115$. The maximum of $(.087-.3528t)(.1+t)$ is below $.014$, so the rational correction absorbs the terms in $t$. The loss coefficient $.702+.001+.115$ is below $.84$, proving the left edge estimate.

## Remaining contour and reconstruction

Keep $v_0=.08\rho$ and the same cutoff prescription $x_*=X(1-v_0)$. Since $|Z''|<6$ on $[.99,1]$,
$$
 0<p-x_*\le .55v_0^2+1.002b/(T-6v_0)<.642b .
$$
Use $\sin t\ge.9999t$ up to $.01T$ in the sine integral. This gives $p-P(1-v)\ge.5235v^2$ on $[0,.01]$, so the excess is at most
$$
 \frac{2\cdot1.571}{3\sqrt{.5235}}(.642b)^{3/2}<.745 b^{3/2}.
$$
The linear penalties are at least $.75$ on the right, $.375$ on the banks and $.345$ on the detours in these units. The earlier integrated estimate holds since $10m^2\exp(-m(.005-1.44\rho)b^{3/2})<.001b$. The descent, curvature, kernel and tail estimates are unchanged. The left integral only decreases in the window bound, since $|W(-d+iy)|=e^{d^2-y^2}b^2/((3b-d)^2+y^2)$.

In the [effective reconstruction](../../a55/crossing.md#reconstruction-at-the-smaller-values-of-tau) the moved line stays inside since $\delta=.5/\sqrt m<.003 b$ and $s\ge s_0>-1.01b$. The estimates involving $s+3b$ and $W$ therefore persist. The pole at $u\in[-b,3/4]$ now costs up to $10/b$ on the boundary. This multiplies only the boundary term by ten. The coefficient is still bounded by
$$
 4.62\left(5.02/\sqrt{\tau}+2.65(1.15+1.01)\right)<28 .
$$
Since $\eta>\kappa$, the quadratic terms have the favorable sign and
$$
 m(C-F(s_0))\le\tau(-.1(\eta-\kappa)+.84b)=-(3.35+\tfrac12\log\tau).
$$
Thus the same contradiction $28e^{-3.35}<.99$ and density conclusion hold. The displayed thresholds follow by substitution and monotonicity. $\square$

