# Earlier onset of the improved exponent

**Corollary.** For arbitrary Euclidean sphere packings the bounds
$$
 \Delta_n<2^{-.60440288 n}\quad(n\ge10^{15}),\qquad
 \Delta_n<2^{-.604402883 n}\quad(n\ge10^{16})
$$
hold in both parities. The same proof gives $.60440288352$ from $2\cdot10^{20}$.

Keep the [polynomial tilt](README.md), its $U$, $b$ and packet. We improve the [effective crossing argument](../../a55/crossing.md) in two places. The signs of the third derivatives on a short strip reduce the loss on its left edge. A closer cutoff lets us spend less on the opposite edge. All constants changed below have [directed checks](threshold.py) with [output](threshold.log).

Write $m=n/2$, $\rho=\sqrt b$, $\tau=mb^2$, $T=\pi/2$, $p=1/T$, $d=2b$, $z=w+d$. Set
$$
 \lambda=1.85,\qquad
 \eta=\lambda\rho+28b+\frac{3.35+\frac12\log\tau}{\tau},
 \qquad q_0=p(1-(1-\eta)b).
$$
We have $\tau>5290$ and $2b<\eta<.005$ by monotonicity for $n\ge10^{15}$. Replace the [two-scale correction](../final/crossing.md) by
$$
 h=U-.76\rho b z-b^2\left(.96\frac z{.94\rho+z}+4.13\frac z{64\rho+z}\right).
$$
The rational part has nonpositive real part decreasing with absolute height at fixed real coordinate. Its modulus is at most $5.09b^2$. The first three derivative bounds are $1.09\rho b,4b,7\rho$ by $j!(.96/.94^j+4.13/64^j)$ after scaling. Thus on the real segment $|h'|\le (1+\lambda\rho)b<1.004b$.

## Real minimum and displaced boundary

Use $Z(w)=w\cot(Tw)/(1-w)$, $D(0)=0$, $D'=1/(1-w)-\pi w/\sin(\pi w)$ and $F=D+h$. The derivative tests in the effective crossing argument still give $-1.01b<s_0<-.98b$ at the minimum of $F$. Here $D'''(0)=2-\pi^2/3$, so $|D'''|<2$ between $s_0$ and zero by $|D^{(4)}|\le657$ from the same Cauchy estimate as at $1$. Thus
$$
 F(s_0)\ge s_0^2/2+b s_0-\lambda\rho b(s_0+2b)-(1.01b)^3/3
 \ge(-.5-\lambda\rho-3b)b^2
$$
by $U'\le b$ and completion of the square.

Use the [displaced-edge notation](../../a14/slit.md#the-displaced-edge) $a_r=\Re Z(1+r+iy)$ and $J_r=\Re D(1+r+iy)-\log a_r$. We have $J_0=\partial_r J_0=0$ and $\partial_r^2 J_0\le1$. With $t=y^2/b$ put
$$
 R(t)=t\left(\frac{.96}{.94^2+t}+\frac{4.13}{64^2+t}\right),\qquad
 C=(-.5-\eta+25b)b^2.
$$
We claim that $J_d+\Re U(-d+iy)-b^2R(t)-I_+(q_0 a_d)\le C$, where $I_+(x)=x-1-\log x$ for $x\ge1$ and zero below.

* For $|y|\ge.1$ use $R(3030)>2.65$, $J_d\le(2+20000b)b^2$ and $\Re U\le0$.
* For $.01\le|y|\le.1$, $R(30)>.96$. The bound $|U'|\le3b$ on circles of radius $.4$ gives $|U'''|\le37.5b$. Integrating from the imaginary axis and using $U''(0)=0$ yields $\Re U\le(-2+37.5(d^2+y^2))b^2$. Thus $J_d+\Re U\le.442b^2$.
* For $|y|\le.01$ and $t\ge1.12$, $R(1.12)>.53$ and $J_d+\Re U\le.01b^2$ by the effective crossing proof.

For $t\le1.12$ the strip $0\le r\le d$ has $|r+iy|<.002$. Here $\Re Z'>0$ and $\Re Z'''>0$ at $1+r+iy$, by $Z'(1)=T$, $Z'''(1)=2T^3$, $|Z''|\le38$ and $|Z^{(4)}|\le2813$. Keeping the signs in two terms gives
$$
 \partial_r^3 J_r=\Re D'''-\frac{a_r'''}{a_r}
     +\frac{3a_r'a_r''}{a_r^2}-2\left(\frac{a_r'}{a_r}\right)^3
 \le6+\frac{6\cdot2.65}{1.5^2}<13.5 .
$$
Here primes on $a_r$ mean $r$ derivatives. We used the sharper local bounds $|Z'|<2$, $|Z''|<2.65$, $a_r>1.5$ from the effective crossing proof. Hence $J_d\le(2+18b)b^2$.

To keep the sign for the tilt as well, write $U=(c/A)H(\sin(\pi w)/A)$. On $|v|=.4$, $|H(v)|<2$ since $|j|\le1$ and each unweighted rational summand is bounded by $.4\sqrt{1+.4^2}/(1-.4^2)<1$ by the [rational formula](../paired/README.md#control-inside-the-domain). Hence $|[v^3]H|<32$ while $H'(0)>.55$. Expansion gives
$$
 \frac{U'''(0)}b=-\pi^2+\frac{6\pi^2[v^3]H}{A^2 H'(0)}<-9.
$$
On $|w|\le.002$, Cauchy's estimate with radius $.5$ gives $|U^{(4)}|\le144b$. Thus $\Re U'''<0$ there and $\Re U'(iy)\ge b$ by two integrations. Oddness and reality make $U(iy),U''(iy)$ purely imaginary. Taylor expansion in the horizontal direction, using $|U'''|\le24b$, gives
$$
 \Re U(-d+iy)\le -2b^2+24bd^3/6\le(-2+b)b^2 .
$$
Finally the effective crossing estimate gives $q_0a_d\ge1+b(V-2b)$ for $V=1+\eta-.84t\in(2b,1.005)$. Consequently
$$
 I_+(q_0 a_d)/b^2\ge\frac{(V-2b)^2}{2(1+bV)}
 \ge .5+\eta-.845t+.3528t^2-4b.
$$
The first step uses integration of $1-1/x$ and the second loses at most $(2V+V^3/2)b$. Since
$$
 (.845-.3528t)(.94^2+t)\le .845\cdot.94^2+
 \frac{(.845-.3528\cdot.94^2)^2}{4\cdot.3528}<.96 ,
$$
we have $R(t)\ge.845t-.3528t^2$. The total error coefficient $18+1+4$ is less than $25$, proving the claim.

## The other boundaries and the integral

Set $P(s)=s/Z(s)$, $X(s)=F'(s)/Z'(s)$, $v_0=.08\rho$ and $x_*=X(1-v_0)$. For $0\le v\le .01$ the [sine integral](../../a14/slit.md#low-real-saddles-and-the-high-tail) gives
$$
 .52v^2\le p-P(1-v)\le .55v^2
$$
using $.999t\le\sin t\le t$ up to $.01T$. Thus
$$
 0<p-x_*\le .55v_0^2+1.004b/(T-38v_0)<.645b.
$$
For $x_*\le x\le p$ we have $1/x<1.571$ and $1-P^{-1}(x)\le\sqrt{(p-x)/.52}$. Integrating their product bounds the [excess](../exponent/low.md#other-boundaries) by
$$
 \frac{2\cdot1.571}{3\sqrt{.52}}(.645b)^{3/2}<.753 b^{3/2}.
$$
The linear penalties on the right, the straight banks and the detours are at least $.76$, $.38$ and $.34$ in units of $b^{3/2}$. The [detour integral](../../a55/detour.md) thus has the required bound by
$$
 10m^2 \exp(-m(.007-1.44\rho)b^{3/2})<.001b,
$$
which holds at $m=5\cdot10^{14}$ and decreases thereafter.

In the [descent proof](../../a41/slit.md#tilt-estimates-and-assembly), $v=1-s$ may now be as small as $v_0>.00014$. For $v\le.01$ use $Z'(s)>1$ and $|Z''(s)|\le 2T^3/3+300v<6$. At the saddle $x=X(s)$,
$$
 F_x''(s)=P'(s)Z'(s)+h''(s)-h'(s)Z''(s)/Z'(s)
 \le .7T^2v+17b<2.5v
$$
since $|h''(s)|\le10b$ and $.7T^2+17\rho/.08<2.5$. For $.01\le v\le.02$ use $.7T^2+87b/.01<2.5$, and for larger $v$ keep the original argument.

For $\ell=(mv)^{-1/2}$ and $J=1.7+300v^2+2500\sqrt{v^2+10^{-6}}$ the kernel cost satisfies
$$
 7\ell+6\ell^2+\frac{J}{.54\sqrt{mv^3}}<.26 .
$$
Indeed $J/v^{3/2}$ decreases for $v\le1+d$ by differentiation, and $J<5$ at $.00014$. We still have $mv>6.99\cdot10^{10}$, so the vertical tails and the omitted Gaussian have the required bounds. The reconstruction lines are displaced only when $v>.24$, so the horizontal estimates persist unchanged. All derivative and height bounds in the remaining steps are those of the effective crossing argument or stronger. In particular its final contradiction follows from
$$
 28\sqrt\tau\, e^{m(C-F(s_0))}\le28e^{-3.35}<.99.
$$
The same normalized packet is applicable since $q_0\ge p(1-b)>.636615$. Thus
$$
 -\frac{\log_2\Delta_n}{n}\ge
 \frac{\log(2\pi)-1+b(1-\eta)}{2\log 2}.
$$
Substitution and monotonicity prove the corollary. $\square$

