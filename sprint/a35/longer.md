# More ambient rows and a dimension convexity formula

The finite method extends to any number $p\ge1$ of ambient rows, under the same representation hypotheses (74), (76), (78), (113) of *Ten Advances*, Ch. 2. Here is a proof, including a way to control dimension ratios by counting pairs of integers. The check in [longer.py](longer.py) exercises the identities at small sizes. Our [large numerical trials](README.md) use at most three rows.

## Edge and packing formulas

Take $n\ge2p+2$. Use a fixed stabilizer weight $b$ with $p-1$ nonnegative integer rows and the ambient weights $u$ with
$$
 u_1\ge b_1\ge u_2\ge\cdots\ge b_{p-1}\ge u_p\ge0.
$$
Write $X_i=2u_i+n-2i$, $Y_j=2b_j+n-1-2j$, $R=n-2p$. For a valid unit increase in $u_a$ put $x=X_a$ and set
$$
 J_e^2=\frac{(x+R)(x+2-R)\prod_{j=1}^{p-1}((x+1)^2-Y_j^2)^2}
 {4x(x+2)\prod_{i\ne a}(x^2-X_i^2)((x+2)^2-X_i^2)}.
$$
This is again the product of the two opposite probabilities. The row product in [the three-row proof](README.md) is already given in arbitrary length. Use it at $(n,u)$ and $(n-1,b)$ for the dimensions $D_u,d$.

Any finite nonzero $v\ge0$ gives numbers
$$
 \lambda=\frac{v^T Jv}{\|v\|^2},\qquad
 s=\frac{(n+2)\lambda-2}n,\qquad
 P=\frac{(\sum_u v_u\sqrt{D_u/d})^2}{\|v\|^2}.
$$
For $0<s<1$ the ordinary projected bound is
$$
 \Delta_n\le \frac{n+2}{2}\frac{P}{1-\max(0,2s-1)^n}
 \left(\frac{1-s}{2}\right)^{n/2}.
$$
Indeed, the graph and simplex proof uses only the representation inputs and the finite support. For the [uniform radial factor](blocks.md) take $n\ge2000$ and
$$
 3\left(\max_{u\in\mathrm{supp}(v)}\sum_i u_i+\binom p2\right)\le n-2p .
$$
Pair each $Y_j$ with $X_j$ for $j<a$ and $X_{j+1}$ for $j\ge a$ in the downward transition. This gives downward probability at most $(X_a-R)/(2X_a)$. Its sum over $a$ is at most $1/3$. The same positive test vector $2^{-\sum_i u_i/2}$ gives the same spectral cap $0.95$. This justifies replacing the denominator $1-\max(0,2s-1)^n$ by $1.885$ in that case.

The [sparse radial proof](radial.md) applies without the size restriction if its tests are checked. Take $C_u=\sum_{a=1}^p u_a(u_a+n-2a)$ and use $\epsilon=2p\cdot2^{-72}$ for the rounding constant. The Casimir jump on each increasing edge is $X_a+1$, and the degree is at most $2p$. Those are the only changes to the estimates for the commutator and its rounded version.

## Convexity of dimension ratios

Let $u$ be any partition with at most $p$ rows. For its dimension $D_u(n)$ encode the multiplicity of each factor $n+q$ by the coefficient of $t^q$ in a Laurent polynomial $F_u(t)$. A denominator gives negative multiplicity. Ignore all positive constant factors. Extend $u$ by zeros, put $a_i=u_i-i$ and take $t>1$. Then
$$
 F_u(t)=\sum_{1\le i\le j<\infty}
 \big(t^{a_i+a_j}-t^{-i-j}\big). \tag{1}
$$
In fact the row product gives
$$
 \sum_{i\le p}\left(t^{2a_i}-t^{-2i}
           +\sum_{h=0}^{u_i-1}t^{h-2i}\right)
 +\sum_{i<j\le p}(t^{a_i+a_j}-t^{a_i-j}).
$$
Subtract the partial sum in (1) with $j\le p$. For each $i\le p$ what remains is
$$
 \sum_{h=0}^{u_i-1}t^{h-2i}
 -(t^{a_i}-t^{-i})\sum_{j=i+1}^p t^{-j}
 =(t^{a_i}-t^{-i})\sum_{j>p}t^{-j}.
$$
This proves (1).

Two consequences give the interpolation result.

1. All coefficients of $F_u$ are nonnegative. The strictly decreasing sequence of $a_i$ is obtained from the negative integers by removing a finite set of integers $-h$, $1\le h\le p$, and adding the same number of distinct nonnegative integers. For a fixed sum $-k<0$, each lost unordered pair, allowing repetition, contains a removed integer $-h$ with $h<k$. Different lost pairs use different such integers. Each added integer $z$ gives a new pair with $-k-z$ unless that partner was removed. These exceptions use distinct removals with $h\ge k$. Therefore new pairs are at least as numerous as lost pairs. At nonnegative sums there are no losses. All shifts lie between $-2p$ and $2\max(u_1,1)-2$ by the finite product above.
2. If $u_i\ge b_i$ for all $i$ after appending zeros, then for every integer $q$ the sum of coefficients in degrees $\ge q$ of $F_u$ dominates that of $F_b$. Indeed each individual pair sum in (1) can only increase, and only finitely many pairs contribute above a fixed threshold. By nonnegativity this also dominates the corresponding sum for $t^{-1}F_b$.

Consequently, in $D_u(n)/D_b(n-1)$ each denominator factor can be paired with a numerator factor of at least as large a shift, by sorting in decreasing order. Let $x=n-(2p+1)$ and suppose $x\ge 2\max(u_1,1)+2p-1$. Then every shift $c$ after rewriting the factors as $x+c$ belongs to $[0,x]$. The log curvature of each factor with respect to $\log x$ is $xc/(x+c)^2$, nonnegative and increasing with $c$ on this range. The pairing shows that the log of the ratio is convex in $\log x$. This conclusion also holds for $\log P$ by closure under positive weighted sums and positive powers. It needs no minimum length for any stabilizer row.

## Interpolating the edge sum

One may check concavity of $\sqrt{x}\,J_e$ in $\log x$ as in the [three-row interpolation](blocks.md). There is also a short general interval test. Use $Z_c=x/(x+c)$ and $W_c=Z_c(1-Z_c)$, and define
$$
 A=u_a-a+p+1,\quad B_j=u_a+b_j-a-j+2p+1,\quad
 C_i=u_a+u_i-a-i+2p+1,\quad d_i=1+\mathbf1_{i=a}.
$$
For any function $f$ of the subscript use
$$
 \mathcal L(f)=\tfrac12 f_A+\sum_{j=1}^{p-1} f_{B_j}
 -\tfrac12\sum_{i=1}^{p}(f_{C_i}+f_{C_i+d_i}).
$$
The edge product gives the first two log derivatives of $\sqrt{x}\,J_e$ in $\log x$ as $1/2+\mathcal L(Z)$ and $\mathcal L(W)$. It suffices to check
$$
 \mathcal L(W)+(1/2+\mathcal L(Z))^2\le0
$$
on the block, for all edges. One can use intervals for each row and for $x$, or split by direction and by smaller boxes as needed. When this holds, summing with coefficients $2v_uv_{u+e_a}/\|v\|^2$ gives the same concavity for $\sqrt{x}\lambda$. Thus the chord of $\log P$ is an upper bound and the chord of $\sqrt{x}\lambda$ is a lower bound, both in the variable $\log x$.
