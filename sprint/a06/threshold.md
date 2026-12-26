# A finite threshold for exponential decay

Here is a fully effective version of the [explicit exponential estimate](explicit.md). The dimension threshold is deliberately large. The [weighted ratio argument](sharper.md) then improves this saving tenfold and lowers the threshold.

**Theorem.** For every integer $n\ge10^{11}$ and $.060n\le k\le.078n$, let $s_0$ denote the largest zero of $K_{k-1}$. Then
$$
 A(n,s_0)\le e^{-10^{-9}n} K_{k-1}(1).
$$
For $.060n\le j\le.06125n$, taking $k=j+1$ and using ordinary projection gives
$$
 \Delta_n\le e^{-10^{-9}n} K_j(1) ((1-s_0)/2)^{n/2}.
$$
The [inverse-square bound](quadratic.md) is available at the same packing degrees $j$ starting at dimension 4096. The comparison to other asymptotic methods in [the overview](README.md) applies here as well.

## Parameters and root bracket

Use [the exponential proof](exponential.md) with the parameters and changes to (10) of [the explicit proof](explicit.md), setting $\gamma=k/n$ exactly and $w=1/n\le10^{-11}$. In particular $M=2\lfloor 10^{-9}n\rfloor\ge200$, $J=2M$, $N=3M$, $L=60M$, $D=\lfloor10^{-5}n\rfloor$, and we use the correction $e^{-.6M}(1+t^{2L+2})F$. We detail the uniform estimates replacing each asymptotic step. The numerical inequalities are checked by **venv/bin/python sprint/a06/threshold.py** and [the explicit checker](explicit.py).

The largest root $s$ of $R=H_k+r^{-1}H_{k-1}$ satisfies $s_0<s$ by interlacing. The largest zero of $H_k$ bounds $s$ above. The squared off-diagonals for the orthonormal harmonic recurrence are
$$
 \frac{Q_i}{4Q_i+(n-2)(n-4)},\qquad Q_i=(i+1)(i+n-2),\quad 0\le i\le k-2 .
$$
Thus twice the maximum off-diagonal bounds $s$ by
$$
 s\le \sigma/\sqrt{(1-2w)(1-4w)}
 <1.000000001\,\sigma<.51
$$
using $Q_i\le k(n+k)$. For $\gamma\le.06126$ the bound is below $.5$. All other interlacing and positivity facts in the setup are finite inequalities.

## Low and high ends

The exact harmonic product ratio (21) in [the explicit proof](explicit.md) replaces the limiting row calculation. For inputs $i,j$ write $g=(i+j)/(2n)$, $d=(i-j)/(2n)$, $z=l/n$ and $u=g-z/2$. For the reference sequence $B_l$ of (13) use $(i,j)=(k,k)$ on even indices and $(k,k-1)$ on odd indices. Its right ratio $B_{l+2}/B_l$ factors as
$$
 \frac{(z+w)/(z+2w)}{1-4d^2/(z+2w)^2}\cdot
 \frac{(1+z-2w)^2-4d^2}{(1+z-2w)(1+z-w)}
 \frac{1-2w+z+u}{.5+z+u}
 \frac{u}{.5-2w+u}.
$$
The first factor lies between $1/2$ and one since $2|d|\le w$. In the ratio starting at $z-2w$ it is at least $.999$ if $z>.0001$. Write $R(z)$ for the remaining factors and $a(z)=z/(1+2z-2w)$. The function **low** in [threshold.py](threshold.py) checks, on $.05999\le g\le.078$ and $0\le z\le.06$,
$$
 \frac{a(z)a(z-w)}{f R(z-2w)}+a(z)+a(z+w)+R(z)<.30,
$$
where $f=.999$ if the whole subinterval has $z>.0001$, and $f=.5$ otherwise. This upper bounds $(T^2B)_l/B_l$ since the weight of the positive shift in $T$ is at most one. For $l=0,1$ the absent backward term has zero numerator. This gives the last bound of (13).

On the same range $[F]_l\ge B_l$. For odd indices use $r a_1>1$. For even indices the exact ratio
$$
 \frac{b_l(k-1,k-1)}{b_l(k,k)}
 =\left(\frac{\lambda+k-1}{\lambda+k}\right)^2
 \frac{\lambda+Q}{2\lambda+Q-1}
 \frac{Q-l}{\lambda+Q-l-1}
 >.99\cdot .5\cdot .029/.58,
 \qquad Q=k+l/2,
$$
multiplies $a_1/r>50$. Also $[C]_l\le10^8 B_l$. Indeed, expand $(t+s)R^2$ by applying $t+s$ to the first factor of $R^2$. The positive weights of the resulting products sum to at most $3(1+1/r)^2<108$, with $k-2\le i\le k+1$ and $k-1\le j\le k$. Compared with the reference pair at the same parity, $Q=(i+j+l)/2$ changes by at most one. The two rising-factorial quotients in (4) at $Q-i,Q-j$ have product maximized by the balanced reference indices, by the decreasing successive ratios of $(\lambda)_a/a!$. The other two quotients at $Q,Q-l$ each change by a factor at most $100$, since $Q-l>.029n$, and the prefactor changes by less than two. This proves the claimed bound.

At $M\ge200$ formula (12) gives $\|P\|_{.30}<10^{-16}$ and $\|P\|_1\le e^{3M}$. In particular $|y(s^2)-1|\le s^2\|P\|_{.30}$. The low argument through $z=.055$ now gives $[\mathcal J]_0\ge[F]_0/2$ and all the needed low signs.

At the high end, expand $C$ into the same products. For $z\ge2\gamma-.0015$ with $l\le i+j$, (21) has $0\le u\le.000751$, $|d|\le10^{-6}$, $-.001501\le z-2\gamma\le10^{-10}$. The [checker](threshold.py) verifies the ratio below $.004$ in these ranges. Above each product degree its coefficients remain zero. This proves (14) directly. The weight $a(z)$ exceeds $.09$ on this range. All $2L$ backward shifts from $z\ge2\gamma-.001$ stay in it since $2Lw\le 2.4\cdot10^{-7}$. The high comparison in [the explicit proof](explicit.md) applies unchanged.

## Middle range

Take $I_0,I$ as in the explicit proof. For the analytic estimate (22), all slope bounds there are valid with $i=k,k-1$ and $k-D-1\le j\le k$. Indeed $(Q-l)/n\ge(.0005-.00001-2w)/2$, and the other small-index lower bounds use $(.05-.00001-2w)/2$. Even after two-index shifts the exceptional slope is below 2100 and all other slopes below 30. The Taylor and ratio inductions then give (23) and (19) with the explicit error $e^{-.8M}$, using only $M/n\le2\cdot10^{-9}$. The range $I$ contains all indices through $2J$ shifts from $I_0$.

For the first inequality of (20), the exact quotient for $b_l(i,j-2)/b_l(i,j)$ from (4) is
$$
 \frac{\lambda+j-2}{\lambda+j}\frac{\lambda+Q}{2\lambda+Q-1}
 \frac{Q-i}{Q-j+1}\frac{\lambda+Q-j}{\lambda+Q-i-1}
 \frac{Q-l}{\lambda+Q-l-1}.
$$
The first and third factors are at most one. The fourth is at most $.5/(.5-.000011)$ by $i-j+1\le D+2$ and $Q-i\ge0$. The second and last jointly are bounded by $1.000000001\,\eta(z)$ as defined in (5) in [fixed powers](powers.md). Use $Q/n\le\gamma+z/2$ and bound the denominators' relative losses $3w/(1+Q/n)$ and $2w/(.5+(Q-l)/n)$ by $4w$ each. The same logarithmic derivative estimate $\eta(z)\le e^{-.25}r^2$ gives the desired bound $.8r^2$.

For the second inequality of (20), the recurrence for $d_j=r^j a_j$ in [the explicit proof](explicit.md) has $A_j\le2.0004$, $B_j\ge.9999$ through $D$, by the upper bound on $s$ and $k-D\le i\le k$. Start with
$$
 d_1<20,\qquad
 d_2/d_1=r(s+1/(r a_1))\frac{n+2k-4}{k-1}<3.1.
$$
Iterating the upper ratio map $x\mapsto2.0004-.9999/x$ gives a bound below $1.03$ at index 50. All earlier ratios are below 4. Thus $a_j\le e^{80}(1.03/r)^j$ through $D+1$.

The transfer cost between adjacent starting terms is at most $e^{50}$ by the explicit proof, since each large factorial index divided by $n$ stays in $[.0002,2]$ including the unit shifts. To spell out the prefactors, set $\theta=.8r^2$ and $\rho_1=1.03/r$. The residual $R-(t-s)p_*$ has two coefficients bounded by $e^{80}\rho_1^{D+1}$ from the recurrence. The product-ratio reduction uses at least $(D-2)/2$ steps. The factors from the four products, the input weight at most five, $\rho_1<5$, $1/\theta<25$, and the comparison of the starting products to $F$ cost together less than $e^{20}$, since both $a_1,a_2>1$. There are at most $6M+2$ successive starting-term comparisons and $(t+s)P(t^2)$ has absolute row sums below $2e^{3M}$. Hence the last residual bound is at most
$$
 e^{600+303M}(1.03\sqrt{.8})^D [F]_l\le e^{-M}[F]_l.
$$
For the last inequality use $D/n\ge10^{-5}-10^{-11}$ and $M/n\le 2\cdot10^{-9}$. Now $e^{-.8M}+e^{-M}<e^{-.6M}$, giving positivity throughout the middle range.

## Final quotient

We have $[F]_0=a_1h_{k-1}/r\ge h_{k-1}$, $h_k/h_{k-1}<20$ by the binomial formula, and $R(1)\le25 h_{k-1}$. Thus $F(1)\le1300 h_{k-1}^2$. We obtain
$$
 A(n,s_0)\le \frac{\mathcal J(1)}{[\mathcal J]_0}
 \le5200 e^{-.6M}h_{k-1}\le e^{-10^{-9}n} K_{k-1}(1).
$$
Indeed $.6M-10^{-9}n\ge18.8$. This proves both threshold statements.
