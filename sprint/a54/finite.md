# A finite angular improvement from dimension one hundred million

**Theorem.** For integers $n\ge10^8$, $.060n\le k\le.078n$ and $s_0$ the largest zero of the Jacobi endpoint kernel $K_{k-1}$,
$$
 A(n,s_0)\le e^{-n/4000000} K_{k-1}(1).
$$
Hence for $.060n\le j\le.06125n$ and $k=j+1$,
$$
 \Delta_n\le e^{-n/4000000}K_j(1) ((1-s_0)/2)^{n/2}.
$$
The second claim uses the ordinary projection argument and $s_0<1/2$ in this range. These are comparisons with specified endpoint formulas.

This extends [a06's finite estimate](../a06/sharper.md). The changes include a direct bound at the low end, a comparison of successive powers at the high end, two separate Taylor radii and a cheaper final quotient. The [exact checks](check.py) and [output](check.log) cover the numerical margins and key algebraic identities. The proof uses no subdivision tables. Run from the project root with SymPy installed.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 19 venv/bin/python sprint/a54/check.py
~~~

## Setup

Use the notation and identities of [a06, powers](../a06/powers.md) and [the exponential construction](../a06/exponential.md). Here
$$
 \gamma=k/n,\quad w=1/n\le 10^{-8},\quad
 r=\sqrt{\gamma/(1+\gamma)}\in(.23,.27),\quad
 \sigma=2r/(1+r^2),\quad
 R=H_k+r^{-1}H_{k-1}.
$$
Write $s$ for the largest zero of $R$, $p=R/(t-s)=\sum_{j=1}^k a_j H_{k-j}$, $F=Rp$, $C=(t+s)R^2$. Interlacing and kernel positivity give $s>s_0$, $a_j>0$, $a_1=(n+2k-2)/k$, and $F,C$ have nonnegative harmonic coefficients. In particular $a_1/r>50$, $ra_1>1$. The row-sum argument of [a06, threshold](../a06/threshold.md) gives
$$
 s\le \sigma/\sqrt{(1-2w)(1-4w)} < 1.00000004\sigma <.51 ,
$$
with $s<.5$ for $\gamma\le.06126$.

Let $T$ be the nonnegative matrix of multiplication by $t$ in the $H$ basis, with row entries $a(z)=z/(1+2z-2w)$ and $1-a(z)$ at indices $l-1,l+1$ when $z=l/n$. Write $B=T^2$. Define
$$
 M=2\lfloor n/4000000\rfloor,\quad J=2M,\quad N=3M,\quad L=60M,
 \quad D=\lfloor .0002n\rfloor .
$$
Thus $M\ge50$, $M/n\le5\cdot10^{-7}=\mu$. Use
$$
 y(x)=(1-x)^M\sum_{j=0}^J\binom{M+j-1}{j}x^j,
 \quad P(x)=\frac{y(x)-y(s^2)}{x-s^2},
 \quad \mathcal J=(y(t^2)+e^{-.58M}+e^{-M}t^{2L+2})F .
$$
We have $y(B)F=y(s^2)F+P(B)C$. For the coefficient absolute sum weighted at $b\ge s^2$, (12) in the exponential construction yields
$$
 \|P\|_b\le M(27/4)^M b^{2M}(1+b)^{M-1},
 \qquad \|P\|_{.30}<.000375,\qquad \|P\|_1\le e^{3M}.
$$
Indeed $M(.30^2\cdot1.30\cdot6.75)^M$ decreases from $M=50$ onward and $M^{1/M}$ decreases there. Also $|y(s^2)-1|\le s^2\|P\|_{.30}$.

For $b_l(i,j)=[H_iH_j]_l$ on its admissible parity set $g=(i+j)/(2n)$, $d=(i-j)/(2n)$ and $u=g-z/2$. We use the exact right ratio of [a06, formula (21)](../a06/explicit.md),
$$
 \mathcal R(z)=\frac{b_{l+2}(i,j)}{b_l(i,j)}
 =\frac{(z+w)/(z+2w)}{1-4d^2/(z+2w)^2}
 \frac{(1+z-2w)^2-4d^2}{(1+z-2w)(1+z-w)}
 \frac{1-2w+z+u}{.5+z+u}
 \frac{u}{.5-2w+u}. \tag{1}
$$

## Low indices

Let $b_l=b_l(k,k)$ for even $l$ and $b_l=b_l(k,k-1)/r$ for odd $l$. We first show on $0\le z\le.060$ that
$$
 [F]_l\ge b_l,\qquad [C]_l\le 300 b_l,\qquad (Bb)_l\le .30 b_l. \tag{2}
$$
For the first inequality use the $a_1$ term of $p$. At odd indices it suffices that $ra_1>1$. At even indices the exact ratio in [a06, threshold](../a06/threshold.md) is at least $.99\cdot.5\cdot.029/.58$ by $k-l/2\ge.030n$ and $k\le.078n$, and multiplies $a_1/r>50$.

To bound $C$, apply $t+s$ to the first factor of $R^2$ before expanding. The weights of the products sum to at most $3(1+1/r)^2<108$, with $k-2\le i\le k+1$, $k-1\le j\le k$. Compare each admissible product with the reference inputs on its parity in the triple integral (4) of [a06, powers](../a06/powers.md). With $Q=(i+j+l)/2$ the factors at $Q-i,Q-j$ are maximized jointly at balanced indices, as their sum is $l$ and the successive ratios of $(\lambda)_a/a!$ decrease, $\lambda=(n-2)/2$. The prefactor changes by less than two. The factors at $Q,Q-l$ are increasing. Only $(i,j)=(k+1,k)$ has $Q$ greater than reference. Its weight is less than one, and increasing $Q$ by one costs at most $2\cdot20$ since $Q-l>.029n$. This gives $2\cdot108+2\cdot2\cdot20<300$.

For the third inequality let
$$
 A=\frac z{1+2z},\quad
 R_*(z)=\frac{1+g+z/2}{.5+g+z/2}\frac{g-z/2}{.5+g-z/2},\quad
 x=\frac{.5+g+z/2}{1+g+z/2}\frac{g-z/2}{.5+g-z/2}\frac{1+g}{g}.
$$
Here $.05999\le g\le.078$, $|2d|\le w$. We have $R_*>.1$, decreasing in $z$, and $1\ge x\ge1-z/(2g)>.499$. For the upper bound on $x$ use the decreasing logarithmic derivative test in (5) of that proof. The lower bound follows by grouping the other factors after extracting $1-z/(2g)$. Direct substitution gives
$$
 W_* = A^2/R_*+2A(1-A)+(1-A)^2R_*
 =\frac{4g(1+g)}{(1+2g)^2}\frac{(1+x)^2}{4x}<.286 .
$$
The first factor of (1) lies in $[.5,1]$ for reference inputs. At $z-2w$ it is at least $1-w/z\ge.9999$ when $z\ge.0001$. The second factor lies between $.9999999$ and one at nonnegative arguments. The last two together lie between $(1-2w)R_*$ and $R_* /(1-4w)$. Thus the right ratio is at most $1.0001R_*(z)$, and the ratio at $z-2w$ when needed is at least $.9998R_*(z)$ for $z\ge.0001$, or $.49R_*(z)$ otherwise.

The backward contribution to $(Bb)_l/b_l$ is at most $1.001 A^2/R_*$ in the first case since $a(z-w)\le a(z)\le(1+3w)A$. In the second it is below $.000001$, including the missing term for $l<2$. The forward contribution is at most $1.0001(1-A)^2 R_*$. The central contribution $a(z)(1-a(z-w))+(1-a(z))a(z+w)$ is at most $2A(1-A)+6w$, by the formula for $a$. This gives (2). Consequently for $z\le.058$ all $2N$ neighboring steps remain in the low range whenever the row exists, and
$$
 [\mathcal J]_l\ge(1-(300+.30)\cdot.000375)[F]_l>.85[F]_l. \tag{3}
$$

## High indices

For $z\ge 2\gamma-.0042$ the same expansion of $C$ gives
$$
 [C]_{l+2}\le .0077[C]_l .
$$
Indeed in each product $|2d|\le2w$, $z\ge.1158$, $0\le2u\le.0042+w$ through its degree. In (1) the first three factors are bounded above by $1.000001,1,1.813$ and the last by $(.0042+w)/(1-4w)$. Above the degree all further entries vanish. Since each backward step has weight at least $.093$ here, whenever $z\ge2\gamma-.0042+2w$,
$$
 (BC)_l\ge .093^2[C]_{l-2}\ge1.1[C]_l .
$$
For $z\ge2\gamma-.004$ this comparison applies at every index used by $B^q$ for $0\le q<L$ since $120\mu+2w<.0002$. Thus $(B^{q+1}C)_l\ge1.1(B^q C)_l$ there. It follows that
$$
 |(P(B)C)_l|\le e^{3M}1.1^{-(L-N)} (B^L C)_l
 \le e^{-M}(B^L C)_l
$$
because $1.1^{57}>e^4$. The high correction suffices by $B^{L+1}F=B^L(C+s^2 F)$.

## Interior sign and error

Use
$$
 I_0=[.058,2\gamma-.004],\qquad I=[.056,2\gamma-.0038].
$$
Every shift of at most $6M+1$ positions from $I_0$ lies in $I$. We prove for $i=k,k-1$ and $k-D-1\le j\le k$ on $I_0$ that
$$
 [y(t^2)H_iH_j]_l\ge -e^{-.60M} b_l(i,j). \tag{4}
$$
Take the matching parity. Conjugate $B$ by $b_l(i,j)$ as in [a06, explicit](../a06/explicit.md), obtaining the positive weights $W_-,W_0,W_+$ with sum $W$ at scaled positions $z-h,z,z+h$, $h=2/n$. The conjugate $U$ of $1-B$ acts as
$$
 Uf=vf-\sum_{e=\pm1} W_e(f(\cdot+eh)-f),\qquad v=1-W .
$$
At any center $z_0\in I$, write $|f|_R$ for the absolute Taylor coefficient sum with radius $R$, and $d_0=\max(1,W(z_0))$.

Each individual weight relative to its value at $z_0$ is majorized coefficientwise in absolute value by $1/(1-410X)$ in the local variable $X$. To see this, write the shifted weights as products of two single-step weights with (21) in [a06](../a06/explicit.md) or its shifted reciprocal. There are sixteen affine factors including inverses. The exceptional factor $Q-l$ or its shift has relative slope at most $1/(.0038-.0002-6w)<280$. At most six factors need the bound $1/(.056-.0002-6w)<18$. They are the two single-step numerators, the two factors $l+1,l+2$ and the two factors $Q-i+1,Q-j+1$, allowing their shifts. Each of the remaining nine slopes is at most two. The sum is below $410$. Multiplying geometric majorants gives the assertion by the multinomial theorem. The central weight is a positive sum of shorter products. We use
$$
 |f(\cdot\pm h)-f|_{R'}\le (|f|_R-|f|_{R'})/A,\qquad R'=R-Ah\ge0,\quad A\ge1,
$$
from the binomial theorem and convexity.

**Small case.** If $|v(z_0)|\le.060d_0$, then $d_0\le1/.94$. Use $A=16$ and starting radius $16Mh\le16\cdot10^{-6}$. The majorant minus its constant term has norm at most $.0067$ there. Thus
$$
 |Uf|_{R'}\le d_0\left((.060+.0067)|f|_{R'}+
 \frac{1.007}{16}(|f|_R-|f|_{R'})\right)
 \le .071 |f|_R.
$$
This gives $|(U^M1)(z_0)|\le .071^M$.

**Large case.** If $|v(z_0)|>.060d_0$, use $A=34$ and starting radius $34Mh\le34\cdot10^{-6}$. The majorant minus its constant has norm below $.0143$, and the derivative majorant is below $425$. Use the weighted induction of [a06, sharper](../a06/sharper.md). For $f_j=U^j1$ set
$$
 D_{j,e}=f_j(\cdot+eh)/f_j-1,\qquad
 p_e=W_e(z_0)/(W_+(z_0)+W_-(z_0)),\qquad
 S_j(R)=\sum_e p_e |D_{j,e}|_R .
$$
As $W_e(z_0)\le d_0p_e$, the assumption $S_j(R)\le.015$ ensures
$$
 H_j=v-\sum_e W_e D_{j,e},\quad
 |H_j-v(z_0)|_R\le d_0(.0143+1.015\cdot.015).
$$
Thus $H_j$ has the sign of $v(z_0)$ at the center and inverse norm at most $33/d_0$. Multiplying by $H_j$ gives $f_{j+1}$ and preserves invertibility on the retained disk. For either shift the norm of the change in $H_j$ at $R'$ is at most
$$
 d_0\left(425\cdot1.015h+\frac{1.015}{34}(S_j(R)-S_j(R'))\right).
$$
Indeed first difference the weights with shifted ratios and then the ratios with unshifted weights. The ratio update adds $(1+D_{j,e})(H_j(\cdot+eh)-H_j)/H_j$ to $D_{j,e}$. Summing with weights $p_e$ costs at most $1.015\cdot33/d_0$ times this bound. Since $1.015^2\cdot33<34$ and $1.015^2\cdot33\cdot425<15000$,
$$
 S_{j+1}(R')\le S_j(R)+15000h,\qquad 15000Mh\le.015.
$$
This closes the induction starting from zero. The $M$ factors have the same sign at the center and $M$ is even, giving $(U^M1)(z_0)>0$.

If a negative term occurs after applying the remaining positive truncated binomial factor, some position within $2J$ of $l$ is in the small case. Every row used by that factor is within scaled distance $4J/n\le 8\mu$ of this position. Thus $W\le1.002/.94<1.066$ on those rows by the Taylor majorant. The total possible loss relative to $b_l(i,j)$ is at most
$$
 (.071\cdot(27/4)\cdot1.066^2)^M < e^{-.60M}
$$
using the binomial sum $\binom{3M}M$. This proves (4).

## Truncation and final quotient

Use $p_*=\sum_{j=1}^D a_j H_{k-j}$ and $F_*=Rp_*$. We check the two truncation estimates of [a06, threshold](../a06/threshold.md) with $\theta=.70r^2$, $\rho_1=1.095/r$.

In the exact formula there for $b_l(i,j-2)/b_l(i,j)$ the product of the second and last factors is at most $(1-4w)^{-2}r^2 x$, taking $g=\gamma$ in the formula for $x$ above. The first and third factors are at most one, the fourth at most $1+(.0002+2w)/(.5-2w)<1.0005$. On $I$, by monotonicity in $z$ and bounding the factors separately at $z=.056$,
$$
 x\le\frac{1.078}{1.078+.028}
       \frac{.56+.028}{.56-.028}
       \frac{.078-.028}{.078}<.691 .
$$
This gives the ratio bound $\theta$ throughout the required input range.

For $d_j=r^j a_j$ the recurrence in [a06, explicit](../a06/explicit.md) has $A_j\le 2\cdot1.00000004\cdot.06/(.06-.0002)<2.0068$ and $B_j\ge.9999$ through $D$. Starting with $d_1<20$, $d_2/d_1\le3.00000008\cdot.06/(.06-w)<3.1$, the positive ratios are bounded by iterating $x\mapsto2.0068-.9999/x$. This gives a bound below $1.095$ at index 50, preserved thereafter, and below four at earlier indices. Hence $a_j\le e^{80}\rho_1^j$ through $D+1$.

The two entries of $R-(t-s)p_*$ are at $k-D,k-D-1$ and have modulus at most $e^{80}\rho_1^{D+1}$. On multiplying by $R$, each product is compared at its output row to a starting product with inputs $i=k,k-1$ and $j=k-1,k-2$ by at least $(D-2)/2$ steps of the ratio bound. These starting products occur with weight at least one in $F$. For them on $I$, (1) is between $e^{-6}$ and $e^6$. Indeed $|d|\le w$, $u\ge.0018$ and $u\le.078$, so the four factors lie respectively in $[.99,2],[.99,2],[1,2],[.0018/.6,1]$. Thus $3M$ parity-preserving steps and one possible adjacent comparison cost $e^{18M+50}$. The latter uses cancellation as in [a06, explicit](../a06/explicit.md), with all five scaled factorial arguments and their unit shifts in $[.0002,2]$, giving $2\cdot10^{20}<e^{50}$. The weights of $R$ are below five, $\rho_1<5$, $1/\theta<28$, and the absolute row sums of $(T+s)P(B)$ are at most $2e^{3M}$. With the four products the extra fixed factors cost at most $4\cdot5\cdot5\cdot28\cdot2<e^{20}$. Therefore on $I_0$,
$$
 |[P(t^2)(t+s) R(R-(t-s)p_*)]_l|
 \le e^{150+21M}(1.095\sqrt{.70})^D [F]_l\le e^{-M}[F]_l .
$$
Here $1.095\sqrt{.70}<e^{-.08}$ and $150w+22\mu<.08(.0002-w)$. In the identity
$$
 y(t^2)F=y(t^2)F_*+y(s^2)(F-F_*)+P(t^2)(t+s) R(R-(t-s)p_*)
$$
the first term has the lower bound (4) applied termwise, and the second is nonnegative coefficientwise. Since $e^{-.60M}+e^{-M}<e^{-.58M}$, all interior signs follow.

Finally $h_k/h_{k-1}\le1.000001/r^2$ by the binomial formula, $a_1\ge.999999(1+r^2)/r^2$, and $1-s\ge .999999(1-\sigma)$. From $[F]_0=a_1h_{k-1}/r$ we obtain
$$
 \frac{F(1)}{[F]_0 h_{k-1}}
 \le \frac{1.000001^2}{.999999^2}\frac{(1+r)^2}{r(1-r)^2}<14.
$$
The multiplier is nonnegative on $[-1,1]$ and $\mathcal J\le0$ on $[-1,s_0]$. By the code bound and (3),
$$
 A(n,s_0)\le\frac{\mathcal J(1)}{[\mathcal J]_0}
 \le 17 e^{-.58M} h_{k-1} \le e^{-n/4000000}K_{k-1}(1).
$$
Indeed $1+e^{-.42M}<1.01$ and $.58M-n/4000000\ge.08M-1\ge3>\log17$. This proves the claimed finite estimates.
