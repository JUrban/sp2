# Stronger weights at the same three bounds

[First check](check.py) · [Output](check.log) · [Angular inequalities](../../mean280/taper/total/README.md) · [Slack identity](../budget.md)

**Claim.** For $(h,N)$ equal to $(1/8,7040),(3/20,7045),(1/5,7070)$, sum over all neighbours at squared distance $4+x$ of a fixed point of a packing of unit balls in sixteen dimensions. Then
$$
 \sum_x (1-x/h)_+\left(1+\frac{4x}{9h}-\frac{x^2}{63h^2}\right)<N .
$$
Each neighbour is counted separately. The bound at $x=0$ is unchanged. For example a neighbour halfway through the interval now contributes $307/504$ instead of $1/2$. This uses the already verified three-angle inequalities. It adds two one-variable tests for each width and no new angular search.

## Proof

Use [the slack identity](../budget.md) with $\psi=0$. Divide the kernels and prices of the corresponding angular certificate by 1024 throughout. Let $F(t)$ be the degree zero projected vector at product $t$, so the degree zero part of $W(t;u,v)$ is $\langle F(u),F(v)\rangle$. With $V_i=\sum_{j\ne i}w_jF(t_{ij})$ we retain $(N-2)\sum_i w_i |V_i|^2$ on the left of the identity. This is one of the squared norms which its proof discards. By degree zero here we mean the degree of the zonal polynomial after projection.

Write $L(t)=D(t)$ on $t<1/2$ and $0$ otherwise. On the former interval $d-\delta_{ij}=(a_i+a_j)/2$, while on the latter it is nonnegative. Dropping the $b m (M-4) A$ term at $M\ge4$ gives
$$
 (N-2)\sum_i w_i\left[|V_i|^2+a_i\sum_{j\ne i}w_j L(t_{ij})\right]
 \ \le\ \Delta\left[(M-2)bM+\sum_{i\ne j} w_i w_j U(t_{ij})\right].
$$
Use vectors $v,z$, a zonal positive semidefinite kernel $P$ and positive constants $c,C$ satisfying
$$
 L(t)\ge c+\langle F(t),v\rangle,\qquad
 U(t)\le C-P(t)+\langle F(t),z\rangle .
$$
These are the two additional tests, for $-1\le t\le 1-2/(4+h)$. Then
$$
 (N-2)\left[c(M-1)A-\tfrac14\sum_i w_i|a_i v-\Delta z/(N-2)|^2\right]
 \le\Delta\left[(C+b)M^2+P(1)M\right]
$$
by completing the square in each $V_i$ and summing $P$ including its diagonal.

If the claim fails, dilate continuously until $M+(3/7)A+\sum_i w_i^2a_i/63=N$. This is possible by continuity at the cutoff and finiteness inside it. Thus $M\ge 9N/13>4$. We have $A>0$ by the original strict inequality $M<N$. Put $s=\sum_i w_i^2 a_i/A$ and $\lambda=3/7+s/63$. Use $\sum w_i a_i^2=(1-s)A$, divide by $A$ and substitute $\Delta=\lambda A=N-M$. The result requires
$$
\begin{aligned}
0\ge R(M,s)={}&(N-2)\left[c(M-1)-(1-s)|v|^2/4\right]
 -\lambda \left[(C+b)M^2+P(1)M\right]\\
 &+(N-M)\langle v,z\rangle/2
 -\lambda (N-M)M|z|^2/(4(N-2)).
\end{aligned}
$$
For $s=0$ and $s=1$ the quadratic in $M$ is concave and strictly positive at both endpoints of $[9N/13,N]$. Since $R$ is affine in $s$, this is impossible.

## Exact data

Use [correction.json](correction.json). The keys `c` and `upper` give $c,C$ in units of $10^{-5}$. For the projected degree zero term set $G=2^{-242}Y_0$ using the **integer** upper triangle in the angular input and its symmetric completion. Thus $F(t)=G^{1/2}X_0(t)$ with the feature vector in the angular proof. For each of $v,z$ take the corresponding 39 integers in units of $2^{-150}$ and multiply the resulting column by $G^{1/2}$. Only rational scalar products are needed. The entries under `p` are nonnegative coefficients in units of $2^{-40}$ on the zonal polynomials of degrees 1 through 12 in dimension sixteen, normalized at one.

As in the [slack calculation](../budget.md), $U(t)=d(t)D(t)+(N-1)K(t)$. Use the prices with their full factor of three before cyclic averaging, then divide by the same 1024 as the other kernels. For each side of $1/2$, the diagonal is
$$
 D(t)=2^{-242}\sum_{k=0}^{36}(1-t^2)^k X_k(t)^\top Y_k X_k(t).
$$
The second new inequality is polynomial between consecutive breakpoints of the prices, all on the mesh of spacing $1/64$ except the cap endpoint. The first is tested separately on both closed pieces. At $1/2$ the side with $L=0$ imposes the stronger condition.
