# Weighting the analytic ratio errors

**Theorem.** For all integers $n\ge10^{10}$ and $.060n\le k\le.078n$, take $s_0$ to be the largest zero of $K_{k-1}$. Then
$$
 A(n,s_0)\le e^{-10^{-8}n} K_{k-1}(1).
$$
In particular for $.060n\le j\le.06125n$ the endpoint with $k=j+1$ satisfies
$$
 \Delta_n\le e^{-10^{-8}n} K_j(1) ((1-s_0)/2)^{n/2}.
$$
For each fixed $.060<\gamma<.078$ and $\sigma=2\sqrt{\gamma(1+\gamma)}/(1+2\gamma)$ we obtain
$$
 \limsup_n \frac{\log A(n,\sigma)}{n}\le
 (1+\gamma)\log(1+\gamma)-\gamma\log\gamma-10^{-8}
$$
by the minimal-degree argument in [the explicit proof](explicit.md). The open interval here ensures the minimal degrees eventually qualify. The kissing angle $\sigma=1/2$ gives a limsup below $.401413531659$ in bits. These are improvements relative to the Jacobi endpoint exponent.

Use [the finite threshold proof](threshold.md) with its notation and references, replacing $M$ by $2\lfloor10^{-8}n\rfloor$ and the correction by $e^{-.53M}(1+t^{2L+2})F$. Hence $M\ge200$, $M/n\le2\cdot10^{-8}$ and still $J=2M$, $N=3M$, $L=60M$. Here $w\le10^{-10}$. The [finite checker](threshold.py) uses this wider interval and $|d|\le5\cdot10^{-11}$ in the low range. In the high range the maximal product degree gives $z-2\gamma\le w\le10^{-10}$. In (20) the denominator losses are still covered by $(1-4w)^{-2}<1.000000001$. All low and high estimates apply. In particular $2L/n\le2.4\cdot10^{-6}<.0005$, and the correction is larger at fixed $M$. The bounds (20) for the discarded terms are unchanged, since $D$ and the intervals are unchanged. Two new estimates suffice in the middle.

## Weighted ratio induction

Use the notation around (22) and (23) in [the explicit proof](explicit.md). Set $R_0=1.55\cdot10^{-6}$ and decrease the radius by $38h$ at each step, where $h=2/n$. This costs at most $1.52\cdot10^{-6}$ in total. The same slope bound 2600 gives the individual bounds at $z_0\in I$
$$
 |W_j-W_j(z_0)|_{R_0}\le.0041\, W_j(z_0),\qquad
 |W_j'|_{R_0}\le 3000\, W_j(z_0).
$$
These also hold for the central weight since it is a sum of products positive at $z_0$. Write $d_0=\max(1,W(z_0))$ and $v=1-W$. We claim
$$
 U^M1(z_0)>0\quad\text{if } |v(z_0)|>.042d_0,\qquad
 |U^M1(z_0)|\le .076^M\quad\text{otherwise}.
$$
In the second case $d_0\le 1/.958$, so (17) gives the one-step norm bound
$$
 (.042+.0041+1.005/38)/.958 < .076 .
$$

In the first case keep the two analytic ratios $D_{j,\pm}$ from (18) in [the general proof](exponential.md). Use fixed positive weights
$$
 p_e=\frac{W_e(z_0)}{W_-(z_0)+W_+(z_0)},\qquad
 S_j(R)=\sum_{e=\pm}p_e |D_{j,e}|_R.
$$
They satisfy $\sum p_e=1$, $W_e(z_0)\le d_0p_e$. Starting at $S_0=0$ we maintain $S_j(R)\le.005$ on successive radii $R=R_0-38jh$. Indeed $H_j=v-\sum_e W_e D_{j,e}$ differs from $v(z_0)$ by at most
$$
 d_0(.0041+1.005\cdot.005)
$$
in norm, so its value has the same sign and its inverse has norm at most $31/d_0$.

For either shift $\xi=\pm h$ and $R'=R-38h$, the difference of $H_j$ has bound
$$
 |H_j(\cdot+\xi)-H_j|_{R'}
 \le d_0\left(3015h+\frac{1.005}{38}(S_j(R)-S_j(R'))\right).
$$
In fact the change of $v$ costs at most $3000hd_0$. Pair each change of $W_e$ with the shifted $D_{j,e}$, bounded at radius $R'$ by $|D_{j,e}|_R$. The cost summed over $e$ is at most $3000hd_0 S_j(R)$. Pair each unshifted $W_e$ with the change in $D_{j,e}$ and use (17) to get the final term.

Apply (18) with the same bound for either shift. Taking the weighted sum contributes a factor at most $(1+S_j(R'))31/d_0$ times this bound. Since $1.005\cdot31\cdot1.005<38$, we obtain
$$
 S_{j+1}(R')\le S_j(R)+95000h,\qquad 95000Mh\le.0038 .
$$
This closes the induction. All $M$ factors $H_j(z_0)$ have the same sign, proving the claim by evenness.

As in the proof of (19) after (23), if a negative contribution is possible, center at an index within $2J$ of $l$ satisfying the small case. The scaled distance between any two reachable indices is at most $4J/n<R_0$, so $W\le1.005/.958<1.05$ at all relevant indices. The binomial sum then bounds the error in (19) by
$$
 \big(.076\cdot(27/4)\cdot 1.05^2\big)^M b_l(i,j)
 \le e^{-.55M}b_l(i,j).
$$

## Transfer in steps of two

For the starting terms of the residual comparison, $i=k,k-1$ and $j=k-1,k-2$. On the interval $I$ the exact right ratio of their product coefficients is between $e^{-10}$ and $e^{10}$ on admissible parity. To see this use the factored ratio in [the threshold proof](threshold.md), with $z\ge.05$, $|d|\le w$, $.00024\le u\le.078$. The first two factors lie between $.99$ and $2$, the third between $1$ and $2$, and the last between $.00024/.6$ and $1$. Thus moving two indices in either direction at fixed inputs costs at most $e^{10}$.

Transfer any starting term from $l'$ with $|l'-l|\le6M+1$ by at most $3M$ such steps, followed if needed by one adjacent comparison costing at most $e^{50}$. All these indices lie in $I$ from $l/n\in I_0$. Keeping the other loss estimates in the threshold proof, the residual error is bounded by
$$
 e^{600+33M}(1.03\sqrt{.8})^D [F]_l\le e^{-M}[F]_l .
$$
Now $e^{-.55M}+e^{-M}<e^{-.53M}$, so the correction suffices. Retain the inequality $[F]_0=a_1h_{k-1}/r>50h_{k-1}$ from the low-index argument. In the last quotient this reduces $5200$ to $104$, yielding the factor $104e^{-.53M}\le e^{-10^{-8}n}$ since $.53M-10^{-8}n\ge4.94$. This proves the theorem.

The [additional scalar checks](sharper.py) and [output](sharper.log) supplement the two earlier arithmetic checks.
