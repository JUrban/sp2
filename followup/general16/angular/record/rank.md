# A sharp rank allowance for positive bisectors

This strengthens one estimate in [Kravatskiy's adaptive method](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/ADAPTIVE.md#finer-mesh). The original [$7099$ certificate](README.md) does not need the improvement.

**Proposition.** Let $X$ be a spherical code in $\mathbb R^n$, $n\ge 2$, with all distinct inner products at most $1/2$. Fix distinct $x,y$ with $t=x\cdot y\in[-1,0]$, put $L=1+t$ and $s_z=(x+y)\cdot z$. Write $q_z=((s_z)_+^2-L)_+$. Then

$$
 \sum_{z\in X\setminus\{x,y\}} q_z \le \min\{L,-(n-1)t\}.
$$

If there are $n$ positive terms then the second upper bound can be replaced by

$$
 (-t)\left(n-2+\frac{\sqrt L(1-\sqrt L)}{2-L}\right)
 \le (-t)(n-2+1/6).
$$

**Proof.** At $t=-1,0$ all terms vanish. Otherwise put $a=\sqrt L$. For the $k$ contributors write $s_i=(x+y)\cdot z_i>a$ and $d_i=(x-y)\cdot z_i$. Then $s_i\le1$, $|d_i|\le1-s_i$ and $0<q_i\le -t$. For $H=\sum s_i^2$, projection onto $x+y$ gives
$$
 \frac{H^2}{2L}\le\left\|\sum_i s_i z_i\right\|^2
 \le\frac{H+(\sum_i s_i)^2}{2}\le\frac{k+1}{2}H.
$$
This proves the first bound $L$.

The $k$ projections perpendicular to $x+y$ have strictly negative pairwise products. A set of such vectors in dimension $r$ has size at most $r+1$, since an affine dependence would give equal positive combinations on disjoint supports whose inner product was negative. Thus $k\le n$. For $k\le n-1$ the result follows.

For $k=n$, project instead perpendicular to **both** $x+y$ and $x-y$. Some pair $i,j$ has nonnegative projected product by the same argument in dimension $n-2$. Consequently
$$
 s_i s_j-L\le -\frac{L}{2-L}d_i d_j
 \le\frac{a^2}{2-a^2}(1-a)^2.
$$
Since $a(s_i+s_j-2a)\le s_i s_j-a^2$, the two terms together contribute at most
$$
 (1+a)(s_i+s_j-2a)
 \le (1-a^2)\frac{a(1-a)}{2-a^2}\le\frac{-t}{6},
$$
where $5a^2-6a+2>0$. Each other term contributes at most $-t$. $\square$

**Sharpness at the junction.** For $t=-1/n$, take $n-1$ points with both products $1/2$, using a centered regular simplex in the $(n-2)$-dimensional complement. More precisely, start with the parallel component $(x+y)/(2L)$ of squared norm $1/(2L)$ and add the simplex of squared radius $1-1/(2L)$, with the single zero vector for $n=2$. All mutual products of the new points are $1/2$, and the sum is $(n-1)/n$. For $n>2$ and $-1/n\le t\le 0$ the same construction at the corresponding radius has mutual products at most $1/2$ and realizes $-(n-1)t$. For $n=2$ away from the junction the two-product construction cannot use a nonzero perpendicular component.

**Consequence for dimension 16.** Both meshes may use $\min\{1+t,-15t\}$ at all their positive-sum hats. This improves the fine upper envelope $\min\{1+t,-15t+.0031\}$ and also the coarser one using $-16t$. The new corner is exactly $-1/16$. The change does not alter any of the negative-sum, difference or integer charges.
