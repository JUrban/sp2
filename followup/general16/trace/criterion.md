# Common neighbors via the third trace

This gives additional choices in the [unrestricted criterion](../../solo16/universal/criterion.md). In this note take separation one and fix a pair at squared distance $d\ge T\ge 8/5$. Let $D=d/2-1$. Write $v_i=r_i+s_i-2$ where $r_i,s_i$ are the squared distances of a common neighbor from the pair.

## A spherical count

For background see Balla, [Small codes](https://doi.org/10.1112/blms.13019), and He, [Spherical codes with $2d+k$ points](https://hexagonmath.org/pdf/2612.02972), Lemma 2.1 of the December 2026 preprint. The latter uses a closely related nonnegative matrix and cubic trace. Here we set the diagonal to zero and keep finite bounds throughout.

There are at most **30** unit vectors in $\mathbb R^{15}$ with pairwise inner products at most $c=.0252$. Equality in the count is possible by taking an orthonormal basis with its negatives.

Suppose we have 31 and let $H$ be their Gram matrix. Write $J$ for the matrix of ones. Define
\[
                    B=I+(cJ-H)/(1-c).
\]
Its diagonal vanishes and all its entries are nonnegative. It is symmetric and $\operatorname{tr}(B^3)\ge0$. At least 16 eigenvalues are at least one, since $B\ge I$ as a quadratic form on the kernel of $H$. At most one is greater than one since $B\le I$ on the orthogonal complement of the ones. The largest eigenvalue $p$ satisfies
\[
                  1\le p\le1+\frac{31c}{1-c}<1.81 .
\]
Let $s$ be the sum of the positive eigenvalues. Thus $s\ge p+15$. The negative eigenvalues sum to $-s$ since the trace vanishes. There are at most 15 of them. By convexity of the cube on the positive half-line,
\[
  0\le\operatorname{tr}(B^3)\le p^3+s-p-s^3/225
                  \le p^3+15-(p+15)^3/225 <0.
\]
Indeed $s-s^3/225$ decreases for $s\ge16$, and the last expression equals $-p(3+p/5-224p^2/225)$. The quadratic in parentheses is positive on the stated interval by concavity. This proves the count.

## A weighted count near a right angle

Choose one of the following parameter sets. A smaller $a$ in the same row is also allowed.

|Maximum $a$|$b$|$K$|$C$|
|---|---|---|---|
|.009|.01|24.7|30.06|
|.025|.026|21.9|30.14|

For $0\le D\le b$, put $W=\sum_i(1-v_i/a)_+$. Then
\[
                W\le\max\{16,C-KD/a\}.                 \tag{1}
\]
To see this retain the $m$ neighbors with $v_i<a$. Take their displacements from the midpoint projected perpendicular to the edge, multiplied by $\sqrt2$. Write $u_i$ for the resulting vectors and set $\delta=a^2/4$. The axial coordinates before scaling have magnitude at most $v_i/(2\sqrt d)$. From separation, as in the [projection calculation](../rank/criterion.md),
\[
 l=1-D-\delta\le |u_i|^2\le 1-D+a=h,\qquad
 u_i\cdot u_j\le (v_i+v_j)/2-D+\delta < a-D+\delta=\eta .
\]
For $\eta\le0$, all off-diagonal products are strictly negative. An affine dependence is impossible, by comparing the convex combinations on its two sides, and $m\le16$. For $\eta>0$ the normalized products are at most
\[
               \eta/l\le(a+\delta)/(1-\delta)<.0252 .
\]
Thus $m\le30$.

Suppose $m>16$. Let $G$ be the Gram matrix and $P$ the orthogonal projector onto the affine dependencies, of rank at least $m-16$. For a real unit vector $x$, split the sum $\sum x_i u_i$ according to the signs of $x_i$, using groups of sizes $m_+$ and $m_-$ that together include every index. In either group the squared norm is at most $(h+(m_\pm-1)\eta)$ times the sum of the $x_i^2$ in the group. By the triangle inequality and Cauchy,
\[
 G\preceq [2h+(m-2)\eta](I-P).
\]
Here we used $GP=0$. Consequently
\[
 P_{ii}\le\kappa=1-\frac{l}{2h+28\eta}
 \le 1-\frac{1-\delta}{2(1+a)+28(a+\delta)}<\frac{14}K .
\]
For the middle inequality the fraction subtracted on the left increases with $D$. For the last, substitute the upper endpoint of $a$.

As in the [affine dependence lemma](../rank/criterion.md), every affine dependence $z$ satisfies
\[
 \sum |z_i|v_i\ge (D-\delta)\sum |z_i|.
\]
Indeed for a nonzero dependence the positive and negative parts have equal sum, and the inner product of their two equal vector sums is nonnegative. Use the off-diagonal bound on that inner product. Taking $z$ to be the projection of a standard Gaussian vector gives the same inequality with $|z_i|$ replaced by $\sqrt{P_{ii}}$. If $D\ge\delta$ this gives
\[
   \sqrt\kappa\sum v_i
    \ge (D-\delta)\sum\sqrt{P_{ii}}
    \ge (D-\delta)(m-16)/\sqrt\kappa.
\]
Hence $W\le m-(D-\delta)(m-16)K/(14a)$. Maximize the affine expression in $m$ at 16 or 30. Since $30+Ka/4\le C$ we get (1). When $D<\delta$, the bound $m\le30$ suffices.

## Continuous shares

Take $a\le e\le .04$, $a>0$, and put
\[
 E=a+(e-a)\min\{1,\max(0,(|D|-b)/(.05-b))\}.
\]
Use the maximum in the [variable-width rule](../varying/criterion.md), with this width, omitting the term $\min\{1/16,D/(8a)-3/160\}$ in the second row only. Add the following candidates before clipping at one.
\[
 \min\left\{\frac1{16},\frac{2j-C+KD/a}{j^2}\right\},
                   \qquad j=16,18,22,26,30.
\]
Write $A$ for the resulting clipped maximum. Then
\[
                  \sum_i A(1-v_i/E)_+\le1 .
\]
For $0\le D\le b$ the new candidates work by (1), using $(2j-y)/j^2\le1/y$ for $y>0$. For $D<0$ the spherical term $1/30+7D/30$ dominates these candidates by comparison of slopes and intercepts. For $D\ge b$, $D>E+E^2$ holds by concavity of the difference from $b$ through $.05$ and constancy of $E$ thereafter, so the strict obtuse case gives the cap of $1/16$. The previous proof of the other candidates uses only $E\le e$, $E=e$ for $D\ge1/16$, and the original width for the old affine term in row one. All these conditions hold.
