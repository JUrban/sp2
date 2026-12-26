# A displacement split for the Gaussian packets

This note strengthens the unit-circle step of [the lead argument](../lead/exponent/arc.md), which uses [Tanaka, §2](https://hexagonmath.org/pdf/2612.05232v1). Retain its notation $n=2m$, $q=\pi r^2/m$, $K_t,S,M$, $X$, $N$, $F$, $H$ and $\ell$. Here $X$ is any finite nonempty $r$-separated configuration.

**Lemma.** For all sufficiently large $n$, if $q\ge .636$, $a,b>0$, $a^2+b^2=1$ and $D=b/a\ge4.075$ then
$$
 [2(1-b)]^{m/2}|S(a+ib)|\le 3MN .
$$
The improvement comes from treating short and long differences of two displacements separately. On the short part we may afford a Gaussian parameter below one. On the long part translating one copy towards the other pays for a slight reduction of the remaining Gaussian parameter.

## Short distances from arbitrary points

For a fixed $0<L\le .72$ the number of centers satisfying $\pi\|X_j-p\|^2/m\le L$ for an arbitrary $p$ is at most
$$
 \exp(m(B(L)+o(1))),\qquad
 B(L)=2[(1+u)\log(1+u)-u\log u],\quad
 u=(1/s-1)/2,\quad s=\sqrt{1-c^2},\quad c=\max(0,1-.318/L),
$$
with $0\log0=0$. Lift the closed ball to its upper hemisphere in one higher dimension by appending one coordinate. Pair distances can only increase, so the resulting spherical code has cosines at most $c$. This is the usual Kabatyanskii–Levenshtein bound, also obtained directly from the [spherical polynomial](../../weighted/README.md#1-spherical-polynomial-and-averaging-inequality) and [Jacobi zero estimate](../../notes/jacobi-local.md#explicit-sturm-estimate-and-rate) here. Indeed, for $k/(n+1)\to v>u$ the largest zero in dimension $n+1$ tends to $\sqrt{1-(1+2v)^{-2}}>c$. The positivity and sign argument for $F(t)=(t-s_k)p(t)^2$ there works for every largest zero $s_k\in(0,1)$, as the $1/2$ restriction applies only in the ensuing radial estimates. Thus summing over the code bounds its size by $M_{n+1,k}$. Stirling's formula and $v\downarrow u$ give the display.

We have $B(L)\le .95 L$ on this range. To verify monotonicity of $B(L)/L$ where $c>0$, write $J=\log((1+s)/(1-s))$. Then
$$
 LB'(L)=\frac{c(1-c)}{s^3}J,\qquad
 B(L)=2\log(1+u)+2uJ\le 2u(1+J).
$$
For $0<c\le.56$ one has $J>2$ and
$$
 \frac{c(1-c)}{2us^3}=\frac{c(1-c)(1+s)}{c^2(1-c^2)}
 =\frac{1+s}{c(1+c)}>2.
$$
Both lower bounds follow by evaluating at $.56$ since $s$ decreases with $c$. Hence $LB'(L)>4uJ>2u(1+J)\ge B(L)$. For $c=0$ the rate is zero. Evaluating $B(.72)<.684$ finishes the check. This uses the [corrected entropy ratio from Astra 22](../a22/README.md#correction-to-the-short-distance-count).

In particular for $C\ge .957$ and all sufficiently large $n$ we have the uniform bound
$$
 \sum_{j:\ \pi\|X_j-p\|^2/m\le .72} K_C(X_j-p)\le 2. \tag{1}
$$
There is at most one center up to squared energy $.15$ by the separation. Cover $[.15,.72]$ by finitely many fixed intervals $[l,L]$ with $L/l\le 1.004$. Each contributes at most $\exp(m(.95L-.957l+o(1)))$, exponentially small.

## Long differences and a shift

For $D\ge2+\sqrt5$ the lead argument applies immediately. Otherwise let
$$
 C=(D-1/D)/4>.957,\qquad t=1/D,\qquad
 P=X_i-X_j,\quad Q=X_k-X_l,\qquad L=\pi\|P-Q\|^2/m .
$$
The absolute packet overlap after stripping off $D^{-m}c_{ik}c_{jl}$ is
$$
 A=K_C(P-Q)K_{t/2}(P)K_{t/2}(Q).
$$
For $L\le.72$, bound $K_{t/2}(P)K_{t/2}(Q)$ by the average of $K_t(P),K_t(Q)$. These terms contribute equally by interchanging $i,k$ and $j,l$. For fixed $i,j$ the matrix in $k,l$ with entries $1_{L\le.72}K_C(P-Q)$ has row and column sums at most two by (1), hence operator norm at most two. With $r_i^2=\sum_k c_{ik}^2$, the contribution to $\|H\|^2$ is at most
$$
 2D^{-m}\sum_{ij} K_t(P) r_i r_j
 \le 8 M^2 N\ell^{-m},
$$
using $\sum_i r_i^2=S(\ell)\le2MN\ell^{-m}$.

For $L>.72$ set $\lambda=.91$ and $t'=t-(1-\lambda)^2>0$. By expansion,
$$
 A=e^{-m(C-\lambda)L}\sqrt{K_1(Q-\lambda P)K_{t'}(P)K_1(P-\lambda Q)K_{t'}(Q)} .
$$
Use the arithmetic mean of the two products under the square root, and interchange indices as above. For fixed $i,j$, the kernel $K_1(Q-\lambda P)$ compares two translated copies of $X$ and thus has operator norm at most $2M$ by the positive-definite two-copy inequality. Consequently this part contributes at most
$$
 2M D^{-m} e^{-.72m(C-\lambda)}\sum_{ij} K_{t'}(P)r_i r_j
 \le 8 M^3 N\ell^{-m}.
$$
Indeed $.72(C-\lambda)+\log(1-.0081D)>.0005$ at $D=4.075$ and the derivative is positive up to $4.237$.

Combining, $\|H\|^2\le16 M^3 N\ell^{-m}$. The unchanged bounds $\|F\|^2\le 2MN\ell^{-m}$ and $(2a)^m |S|^2\le N\|H\|\|F\|$ prove the lemma since $32^{1/4}<3$ and $2a\ell=2(1-b)$.

## Operator norm without partitioning the weights

The same bound holds directly in operator norm. This short argument also applies to the lead argument at $D\ge2+\sqrt5$ with constant $2$ and no separation condition. It gives an alternative to [the dyadic decomposition](../a04/weighted.md).

Write $A_z=(K_z(X_i-X_j))_{ij}$. For arbitrary complex $u$, put $v=A_z u$. Insert coefficients $|v_j|^2$ into $F$, and multiply $c_{ik}$ by $\overline{u_i}u_k$ in $H$. The phase in $\int H\overline F$ is $+\pi i b(\|X_i-X_j\|^2-\|X_k-X_j\|^2)$, so the overlap gives $|v_j|^2$ before multiplication by the weight of $F$. Thus
$$
 (2a)^m\|v\|_4^4=\langle H,F\rangle,\qquad
 \|F\|^2\le 2M\ell^{-m}\|v\|_4^4,\qquad
 \|H\|^2\le16 M^3\ell^{-m}\|u\|_4^4 .
$$
For the last estimate replace $r_i^2$ throughout by $\sum_k |u_i|^2 |u_k|^2 c_{ik}^2$, so $\sum_i r_i^2\le 2 M\ell^{-m}\|u\|_4^4$. Applying Cauchy–Schwarz and dividing for $v\ne0$ gives
$$
 [2(1-b)]^{m/2}\|A_z\|_{4\to4}\le 32^{1/4} M.
$$
Since $A_z$ is symmetric, $A_z^*=\overline{A_z}$ and hence $\|A_z^*\|_{4\to4}=\|A_z\|_{4\to4}$. The largest eigenvalue of $A_z^* A_z$ is bounded above by its $4\to4$ norm. Therefore $\|A_z\|_{2\to2}\le\|A_z\|_{4\to4}$, as claimed.

## Variable widths beyond the unit circle

There is a useful stronger consequence when $z=a+ib$ has $\rho=|z|\ge1$, $D=b/a\ge4.075$, $a\le1$ and $\rho\le D$. In the same range of $n,q$ we have
$$
 [2(\rho-b)]^{m/2}\|A_z\|_{2\to2}\le 3M. \tag{2}
$$
This beats the trivial rescaling of the unit-circle estimate by a factor $\rho^{m/2}$. To see this, apply the packet **identity** at $z/\rho$ to the points $\sqrt\rho X_i$, reserving all estimates until after returning to the original coordinates. Write $\ell=(\rho-b)/a$. Then $\rho\ell=a\rho/(\rho+b)\le1$. For the fourth-power argument the formulas become
$$
 (2a/\rho)^m\|v\|_4^4=\langle H,F\rangle,\qquad
 \|F\|^2\le2M\ell^{-m}\|v\|_4^4,\qquad
 \sum_i r_i^2\le 2M(\rho\ell)^{-m}\|u\|_4^4 .
$$
Indeed $F$ uses the kernel $K_{\rho/\ell}$ and $r_i^2$ uses $K_{\rho\ell}$. The absolute overlap retains its prefactor $D^{-m}$, with new parameters
$$
 C=\rho(D-1/D)/4,\qquad t=\rho/D .
$$
For $C\ge1$ the original two-copy estimate applies directly since $t\le1$. Otherwise $D<2+\sqrt5$ and the short and long arguments apply unchanged with $t'=t-.0081$, since $C$ only increases and $t'/t\ge1-.0081D$. Both cases now give
$$
 \|H\|^2\le 8 M^2 (Dt)^{-m}\sum_i r_i^2
 \le16 M^3(\rho^2\ell)^{-m}\|u\|_4^4 .
$$
The extra factor in the norm cancels the scale in the mixed product, leaving $2a\ell=2(\rho-b)$ as required.
