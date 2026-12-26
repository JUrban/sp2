# A fourth radius by integration in one simplex coordinate

Use [the notation of the dihedral proof](README.md) with $y>R$ and $q\le y$. Write $d$ for the squared pivot radius preceding $b$. We prove a lower bound for the exterior fraction conditional on the penultimate facet. Given any lower bound $B_1$ on the conditional mean of $b$, the actual conditional exterior fraction is at least
$$
 (1+J_4(y)(B_1-b_0)) f(B_1,c,q),
$$
where, with $U(v)=4-4/v$ and $B_*=U(U(y))$,
$$
 J_4(y)=\frac{G(y)}{y-d_0}\min\left(1,\frac{R-d_0}{U(B_*)-d_0}\right)L_{n-2}(B_*).
$$
Here $L$ is the [successive omission coefficient](README.md#short-vertices). With $s_*=\sqrt{(R-d_0)/(y-d_0)}$ rounded down to multiples of $10^{-16}$, use
$$
 G(y)=\frac{3s_*(1+s_*)}{2(1+s_*+s_*^2)}.
$$

## Individual flags

Let $\bar d=\min(d,R)$. Replace $d_0$ by $\bar d$ in the [ordered integral for $f$](../../flags/README.md). If $d$ is larger this still gives a lower bound. We compare the two integrals pointwise in the final triangle coordinates, whose effective squared radius $W$ satisfies $W\le q\le y$. At $W\le R$ the original kernel is zero. At $W>R$ put $m=n-2$. Only the final ratio
$$
 p_m=\frac{W-R}{W-\bar d}
$$
varies among the $p_j$. The integral remains valid at $\bar d=R$ by continuity or the same substitution with $p_m=1$.

Fix the first $m-1$ nonnegative coordinates $v_j$ in the simplex integral. Integrate in the last coordinate from zero to $T=1-\sum_{j<m}v_j$. Put $B=1-\sum_{j<m}p_jv_j\ge T$. The varying factor integrates to
$$
 \int_0^T p_m\sqrt{B-p_m v_m}\,dv_m
 =\tfrac23 B^{3/2}\left(1-(1-p_m T/B)^{3/2}\right).
$$
Ignore the null boundary $T=0$. Set $\alpha=(W-R)T/((W-d_0)B)$, $v=(\bar d-d_0)/(W-d_0)$ and $H(v)=1-(1-\alpha/(1-v))^{3/2}$. Then $0<\alpha\le(y-R)/(y-d_0)\le23/40$ by the verifier, and $0\le v\le1-\alpha$.

We have $H(v)\ge H(0)(1+G(y)v)$. Indeed
$$
 H'(v)=\frac{3\alpha\sqrt{1-v-\alpha}}{2(1-v)^{5/2}}.
$$
This first increases and then decreases, allowing either segment to be empty. Therefore the minimum secant slope from zero occurs at an endpoint, including the derivative at zero. The right endpoint slope is $\sqrt{1-\alpha}$, at least $H'(0)$ since $3\alpha/2<1$. For $s=\sqrt{1-\alpha}\ge s_*$,
$$
 H'(0)/H(0)=\frac{3s(1+s)}{2(1+s+s^2)}\ge G(y)
$$
by monotonicity in $s$. Integrating now gives at each flag the lower bound
$$
 \left(1+\frac{G(y)(\bar d-d_0)}{y-d_0}\right) f(b,c,q).
$$

## Averaging

Given the face with squared radius $b$, the previous omission has the conditional circumcentric volume distribution. Since $d\le U(b)\le U(B_*)$, clipping to $R$ retains at least the fraction $\min(1,(R-d_0)/(U(B_*)-d_0))$ of $d-d_0$. The conditional mean of $d-d_0$ is at least $L_{n-2}(B_*)(b-b_0)$ by the successive omission bound and monotonicity. Consequently the last display averages to at least $(1+J_4(y)(b-b_0))f(b,c,q)$.

Both factors are nonnegative increasing functions of $b$ with $c,q$ fixed. The mean of their product is at least the product of means by pairing two independent samples. Apply Jensen to $f$ as in the main proof and use the lower bound $B_1$ on the mean of $b$. This proves the claimed conditional estimate.
