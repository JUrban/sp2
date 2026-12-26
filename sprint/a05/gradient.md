# A further bound on negative cosines

This estimate works in any dimension $n$ and is independent of the [numerical bound](README.md). It can be added to the [positive cosine estimate](weighted.md) in §2. Use the [gradient identities](../a19/README.md) at a short vertex. Write $N=n+1$, $t=1-q/2>0$, $y_i$ for its nearest sites relative to the vertex, $G_i$ for the affine barycentric gradients and $D=\sum_i\|G_i\|^2$. Set
$$
 d=\frac n{Nq},\qquad D_0=\frac{n^2}{Nq},\qquad
 L=\sum_{i<j}(G_i\cdot G_j)_+.
$$
Thus the sum of the positive cosines weighted by $g_i g_j$ is $D/2+L$, where $g_i=\|G_i\|$. If $L>0$, let $m$ count the pairs with $G_i\cdot G_j>0$. Then
$$
 D-D_0\ \ge\ \frac{8t}{\min(N,2m)}\left(2L+\frac{2dm}{N}\right)^2 .
$$
In particular $D-D_0\ge 32t L^2/N$ without needing the count.

Indeed, put $\bar y=N^{-1}\sum_i y_i$. Affine barycentric gradients satisfy
$$
 (y_i-\bar y)\cdot G_j=\mathbf{1}_{i=j}-1/N.
$$
As $\sum_i\|y_i-\bar y\|^2\le Nq$, this gives
$$
 \sum_i\|G_i-d(y_i-\bar y)\|^2\le D-2dn+d^2Nq=D-D_0.
$$
For each $i$ let $I_i$ consist of all $j\ne i$ with $G_i\cdot G_j>0$, and put $H_i=\sum_{j\in I_i}G_j$. Write $p_i=\sum_{j\in I_i}\lambda_j$ for the corresponding barycentric mass. The gradient Gram formula and the nonnegative inverse matrix $B$ with row sums $\lambda_j/t$ imply
$$
 2\|H_i\|^2=\sum_{j,k\in I_i} B_{jk}-p_i^2/t
 \le p_i(1-p_i)/t\le1/(4t).
$$
At most $\min(N,2m)$ of the $H_i$ are nonzero. Finally
$$
 \sum_i (G_i-d(y_i-\bar y))\cdot H_i=2L+2dm/N.
$$
Apply Cauchy to finish.

For example, in dimension seven at $q=1.878$, the weaker count-free bound gives $D-D_0\ge0.244 L^2$. If $L\ge1$ this already raises the gradient lower bound by more than seven percent. Otherwise the weighted positive cosine sum is at most $D/2+1$. The numerical effect depends on whether the short or long comparison limits the exterior estimate.
