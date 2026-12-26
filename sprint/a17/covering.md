# Covering maximal unions in dimensions 15 and 16

At separation $\sqrt2$, take any union of the maximum possible number of disjoint isometric copies of $D_j$ for $j=15,16$. Allow independent orientations and arbitrary offsets. The following universal squared covering radii are sharp.

| $j$ | Number of copies | Squared covering radius at most |
|---:|---:|---:|
| 15 | 16 | $7/4$ |
| 16 | 32 | $3/2$ |

The first result removes the common-orientation hypothesis of the [earlier bundle result](../../local/maximal-checkerboard-bundles.md). The second uses the [two-shell bound](unions16.md). These are bounds in all of Euclidean space, including for points outside any common grid.

## Two vanishing sums

Write copy $i$ as $b_i+U_iD_j$. In its coordinates at a target point $y$, let
$$
 x=U_i^T(y-b_i),\quad c_h=\cos(2\pi x_h),\quad
 z_i=\sum_h c_h,\quad T_i=j-\sum_h c_h^2 .
$$
We will use
$$
 \sum_i z_i=0,\qquad \sum_i (z_i^2+T_i-j)=0. \tag{1}
$$
In dimension 16 these are exactly cancellation on the two shells at equality in the [two-shell proof](unions16.md). Indeed the sums are trigonometric polynomials, with each frequency coefficient proportional to the vanishing sum over rotated dual lattices containing that frequency.

In dimension 15, [the equality result](../../geometry/unions.md) puts every site in the half-grid of each frame. Relative to any other frame, every site has at least eight half-odd coordinates. Otherwise rounding with a parity correction costs strictly less than two. Thus $z_i\le-1$ on every other copy. Now sum the averages of $z_i$ over all ordered pairs of copies as in the two-shell proof. The total is nonnegative by the sum-of-squares formula on the first shell, and at most $16\cdot15-16\cdot15=0$. Hence $z_i=-1$ on every other copy by full support, and the first shell cancels. On the second shell the analogous polynomial $z_i^2+T_i-15$ has value $15^2-15$ on the same copy and $1-15$ on every other copy, so the corresponding total is again zero. The two shells are complete also in dimension 15 since vectors with all half-odd entries have squared length at least $15/4$. This proves (1).

In what follows write $a_h\in[0,1/2]$ for the distance of $x_h$ to an integer, $Q=\sum_h a_h^2$, $m=\max a_h$, and $D=\operatorname{dist}(x,D_j)^2$. Always
$$
 D\le Q+1-2m. \tag{2}
$$

## Dimension 15

For one frame omit $i$ and suppose $D>7/4$. Then $Q>3/4+2m$, so $15m^2>3/4+2m$ and $m> 29/100$. We claim
$$
 z+T/15<1. \tag{3}
$$
For $a\in[0,m]$ put $t=2a$ and $s=\sin(\pi t/2)$. The contribution to $15-z-T/15$ is
$$
 1-\cos(2\pi a)-\sin^2(2\pi a)/15
 =2s^2(13+2s^2)/15\ge a^2 B(t),
$$
where $B(t)=2(3-t^2)^2(13+2t^2)/15$ by $s\ge t(3-t^2)/2\ge t$ as [proved here](unions16.md). This $B$ decreases on $[0,1]$. For $u=2m\in[0.58,1]$ one has $(3/4+u)B(u)\ge14$. Indeed the logarithmic derivative of this product is
$$
 \frac1{3/4+u}-\frac{4u}{3-u^2}+\frac{4u}{13+2u^2},
$$
which is decreasing there since its derivative is at most $-4/3+4/13<0$. The minimum is at an endpoint, and the values are greater than 14 at $0.58$ and exactly 14 at 1. Summing the lower bound and using $Q>3/4+2m$ proves (3).

If $z\ge0$, (3) gives $z<1$ and
$$
 z^2+14z-15+T < z^2-z\le0.
$$
For $z<0$, Cauchy gives $T\le15-z^2/15$, so the left hand side is at most $14z(z+15)/15\le0$. If all copies missed the target by squared distance greater than $7/4$, at least one $z_i$ would be nonnegative by (1). The total of these polynomials would be negative, contradicting (1).

For sharpness take the 16 linear phase words on the 15 nonzero points of $\mathbb F_2^4$ as in the [union theorem](../../geometry/unions.md). The all-halves point has 7 or 15 half-odd differences from each phase, with the smaller count attained.

## Dimension 16 admits opposite pairs

Fix any constituent as reference $D_{16}$. On it $z_{\rm ref}=16$, and on each other copy $z_{\rm ref}$ is 0 or $-16$ by the two-shell equality conditions. The mean of $z_{\rm ref}$ summed over copies is zero by cancellation on the first shell. Thus some other copy $b+UD_{16}$ has a site with all coordinates half-odd.

We show this copy is parallel to the reference. All vectors in $2UD_{16}$ are integral, and their binary reductions have weight 0 or 8, since translating that site yields a site with 16 or 8 half-odd coordinates. By applying half-grid containment in the reverse direction, all columns of $2U$ belong to $D_{16}^*$. Their length is two. A column with 16 entries $\pm1/2$ is impossible since doubling it gives a weight-16 reduction. Thus the columns are signed doubled unit vectors or have four entries $\pm1$ with all others zero. Mixing these types would give a sum of two columns of binary weight four. If all columns are of the latter type then their supports must be equal or disjoint, since the symmetric difference has size 0 or 8. The supports cover all 16 coordinates by invertibility. Adding one column from each of the four disjoint supports would give weight 16, also impossible. All these column combinations are images under $2U$ of even-sum vectors. Thus $U$ is a signed permutation.

The opposite copy consequently has $z_{\rm ref}=-16$ throughout. It is unique by the mean-zero identity. Every copy has such a partner, and this relation is symmetric, so the 32 copies split into 16 pairs. Within each pair, in matched coordinates the vectors $c$ are negatives of one another at any target.

By the second identity of (1), at least one frame has $z_i^2\ge\sum_h c_h^2$. Passing to its opposite if necessary we may assume
$$
 z\ge\sqrt{\sum_h c_h^2}. \tag{4}
$$
The rest of the proof shows that this frame is within squared distance $3/2$.

## A scalar estimate for dimension 16

Let $p(a)=\sin^2(\pi a)$ and $f(a)=p(a)+p(a)^2$. We prove
$$
 D>3/2\quad\Longrightarrow\quad\sum_h f(a_h)>12. \tag{5}
$$
This suffices since $\sum_h f(a_h)=12-z+\tfrac14\sum_h c_h^2$, whereas (4) and $\sqrt{\sum c_h^2}\le4$ imply that this expression is at most 12.

Suppose $D>3/2$. By (2), $Q>1/2+2m$, forcing $m>1/4$. Split into two ranges.

**First range, $m\le3/8$.** Put $u=4a-1$ and $s=\sin(\pi u/2)$. Then
$$
 f(a)-3/4=s+s^2/4\ge
 \begin{cases}
 (13/16)u(2+u),&-1\le u\le0,\\
 (13/20)u(2+u),&0\le u\le1/2.
 \end{cases} \tag{6}
$$
For $0\le u\le1/2$ the cubic Taylor lower bound gives $s\ge1.4u$, and $1.4+0.49u\ge(13/20)(2+u)$. For negative $u$ write $v=-u$. The quintic Taylor upper bound and the cubic estimate in [the two-shell proof](unions16.md) give
$$
 v(3-v^2)/2\le -s\le 1.572v-0.56v^3
$$
using $3.14<\pi<22/7$. Substituting these into the positive square and the linear term in $s+s^2/4$ leaves a surplus of at least
$$
 v(0.053-0.25v+0.56v^2-0.375v^3+0.0625v^5).
$$
The polynomial in parentheses has coefficients $(106,6,18,67,78,101)/2000$ in the basis $\binom5k v^k(1-v)^{5-k}$, so (6) follows.

Write $U=4m-1\le1/2$. For $u_h=4a_h-1$ the sum of $u_h(2+u_h)$ is $16Q-16>8U$, and its positive terms sum to at most $16U(2+U)\le40U$. Thus (6) gives
$$
 \sum_h(f(a_h)-3/4)>(13/16)8U-(13/16-13/20)40U=0.
$$

**Second range, $3/8\le m\le1/2$.** We show $f(a)\ge12a^2/(1/2+2m)$ for $0\le a\le m$, which proves (5) after summation. Set $t=2a$, $s=\sin(\pi t/2)$. For $0\le t\le3/4$ it suffices to show
$$
 f(a)=s^2+s^4\ge(12/5)t^2.
$$
For $t\le0.3$ the cubic Taylor bound gives $s\ge t(1.57-0.65t^2)\ge1.5t$, so $s^2+s^4\ge t^2(1.57^2-2\cdot1.57\cdot0.65t^2+1.5^4 t^2)$. For $0.3\le t\le3/4$, the cubic $s\ge t(3-t^2)/2$ gives $(s^2+s^4)/t^2\ge (3-x)^2/4+x(3-x)^4/16$ for $x=t^2$. The derivative of the last expression has the sign of $(3-x)^2(3-5x)-8$, decreasing over the interval. Its minimum value for the expression itself thus occurs at one of $0.09,9/16$, both giving more than $12/5$.

For $3/4\le t\le1$ let $h=1-t\in[0,1/4]$. The same cubic lower bound gives $s\ge1-3h^2/2$, whence $s^2+s^4\ge2-9h^2$. Consequently
$$
 (1/2+2m)f(a)-3t^2\ge(3/2-h)(2-9h^2)-3(1-h)^2
 =h(4-16.5h+9h^2)\ge0.
$$
This proves (5), and so the covering bound.

To see sharpness in dimension 16 take all affine functions on $\mathbb F_2^4$ for the binary phase words. The half-word of $x_1x_2+x_3x_4$ is at squared distance $3/2$ from their union. Indeed its Hamming distances from affine functions are 6 and 10, since the sign sum of the difference factors into two sums of absolute value 2. Thus the global bound is attained.
