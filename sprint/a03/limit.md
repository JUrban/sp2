# Exact asymptotic angle correction

Consider the [two angular families](README.md) at the same degree index $k$, with $k/n\to\gamma>0$. Write
$$
 r=\sqrt{\gamma/(1+\gamma)},\qquad p=\frac{r^2}{1+r^2},\qquad
 \sigma=\frac{2r}{1+r^2}<\tfrac12 .
$$
Relative to the odd angular endpoint $u=0$ at the same $n,k$, the limiting projection bound at fixed $u\ge0$ on the odd branch is multiplied by
$$
 A(u)=\frac{1+r^2u}{1+u}
       \exp\left[\frac{(1+r)^2(1-r^2)}{2(1+r^2)}
                       \frac{u}{1+ru}\right]. \tag{1}
$$
This is also the ratio to the **even** endpoint $u=0$ when both angles lie on the even branch. A common radial factor cancels. In particular the odd choice $u=1$ minimizes the limiting ratio over both standard intervals, with the endpoint comparison
$$
 \limsup_{n\to\infty}\frac{\Delta_n}{B_{n,k}}
 \le (1+r^2)\exp\left[\frac{(1+r)(1-r^2)}{2(1+r^2)}-2\right].
$$
The factor is about $0.2487$ at $\gamma=.061$. The reference is the classical Jacobi endpoint bound. This accounts only for the freedom to move inside the prescribed angle intervals.

## Derivation

On either branch the roots of $q_{k-1}$ and $q_k$ have largest values converging to $\sigma$ by the [Jacobi recurrence argument](../../notes/audit-weighted.md). All nonnegative final shifts have largest root trapped between these by interlacing and monotonicity. Thus $s(a)\to\sigma$ uniformly. The formulas for $X,Y$ in [the local shape calculation](README.md) give
$$
  Y/d\to p(1-p)+\sigma a+a^2=(\sqrt{p(1-p)}+a)^2
$$
uniformly on bounded $a\ge0$. Since $s'(a)=-(1-s^2)/Y$ and the shift for coefficient $u$ tends to $up$, one obtains
$$
 \frac n2\log\frac{1-s(a)}{1-s(0)}\to
 \frac{1-r^2}{2(1+r^2)}(1+\sigma)
 \int_0^{up}\frac{dx}{(\sqrt{p(1-p)}+x)^2}
 =\frac{(1+r)^2(1-r^2)}{2(1+r^2)}\frac{u}{1+ru}.
$$
The quotient $P_{k-1}(1)/P_k(1)$ tends to $r^2$ on both branches. This proves (1), uniformly for bounded $u$. The same formulas show $L=O(1)$ and $V=o(n^2)$, since $e=O(1)$ and the leading terms in $V/n^2$ cancel by $4\gamma(1+\gamma)(1-\sigma^2)=\sigma^2$. The [local averaging argument](../../notes/audit-weighted.md) therefore permits any fixed $D<4$ for large $n$ and a sufficiently large fixed cutoff depending on $D$. Taking $D\uparrow4$ gives the additional factor $2/e^2$.

Finally
$$
 \frac{d}{du}\log A(u)=
 \frac{(1-r^2)(1-r)^2(u-1)(1-r^2u)}
      {2(1+r^2)(1+u)(1+r^2u)(1+ru)^2}.
$$
The odd interval tends to $[0,1/r^2]$, so the minimum is uniquely at $u=1$ and is strictly below $A(0)$. On the even interval $[0,1]$ the minimum is at $u=1$, whose angular bound equals the odd $u=0$ bound exactly. These asymptotic statements use the same degree index for both branches.
