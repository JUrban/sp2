# Remaining case after excluding squared distance five

December 29, 04:28 UTC. The [shared-coordinate theorem](../halves.pdf) leaves $P$ spanning a maximal totally singular space $W$ whose first projection has odd dimension. The inverse image in $G$ is $E_8\oplus E_8$. In particular the elementary case of four roots with independent labels is worth testing.

**Coordinate inequalities.** Fix any coordinates coming from an automorphism of $G$. For each signed unit $a$ at position $i$, define $Y_a$ as before and $k_a$ using only the roots in $P$ which are integral in these coordinates. If $k_a=1$, write the unique other endpoint as $b$. In the other two cases set $b=0$. Define
$$
 D_a=16-8k_a-|Y_a|,\qquad v_a=\sum_{y\in Y_a}(y-a)+4b .
$$
Then $D_a\ge0$. In addition $2|(v_a)_j|\le D_a$ for each coordinate $j$. For this refinement, split $Y_a$ into the groups with a given half sign at a shared coordinate. Use one group only in the case $k_a=1$. In a group of size $p$, the residuals $r=y-a$ have length $\sqrt2$, pairwise nonpositive products, and the same entry $1/2$ or $-1/2$ on the splitting coordinate. The squared norm of their sum off that coordinate is at most $p(8-p)/4$.

* For $p\le4$ the componentwise estimate $(8-p)/2$ on each other coordinate follows by summing absolute values. For $p=8$ the sum on each other coordinate is zero.
* For $p=5$ the norm bound is $\sqrt{15}/2$, so the components have magnitude at most $3/2$. For $p=6$ a component of magnitude $3/2$ would force at least seven more half entries off the splitting coordinate. Indeed the parity pattern of doubled residual sums is an affine word, and the splitting coordinate has even parity at $p=6$. The squared norm would be at least four, impossible. The bound is thus one.
* For $p=7$, there are at least seven more half entries since the splitting coordinate has odd parity. Their minimum squared norm $7/4$ already attains the upper bound. So the magnitude of every other component is at most $1/2$.

On the splitting coordinate itself the estimate for the error follows from the count. Adding gives the stated bound in all cases. These inequalities are linear once $P$ is fixed.

## An additional estimate for a half root

Take a half root $x\in P$ with $x\cdot a=1/2$. Every member of $Y_a$ then has $x\cdot y=1/2$ or $-1/2$ because the two distinct affine hyperplanes intersect in four positions or are complementary. The value zero is forbidden. Write $h$ for the number with $x\cdot y=-1/2$. In fact $h\le D_a$.

To check this, suppose first that the splitting coordinate lies outside the support of $x$. In either of the two groups of size $p$ with a common half sign, the number $h_p$ of such negative products satisfies $h_p^2\le7p(8-p)/16$ by projecting $x$ off $i$ and the splitting coordinate. Hence $h_p\le8-p$ by rounding down for $p=0,\ldots,8$. The same proof applies to a single group at $k_a=1$.

Otherwise first consider $k_a=1$. Since the inner roots have nonpositive products, $x\cdot b=-1/2$. The group has half sign agreeing with $x$ at that index. Thus the product of $x$ with the residual cannot be $-1$, which would require all four signs opposite. Here $h=0$. For $k_a=0$, denote by $p,q$ the sizes of the agreeing and opposite groups, respectively. All $h$ negative products are in the opposite group. Removing the splitting coordinate and $i$ gives
$$
 p^2/16 \le 3p(8-p)/8,\qquad
 (h-q/4)^2\le3q(8-q)/8.
$$
Thus $p\le6$ and $h\le10-q$ by checking $0\le q\le8$. This proves $h\le D_a$ in this case too. An empty $Y_a$ needs no argument.

These estimates concern each $x$ individually. Do not sum $h$ over many choices of $x$ against the same deficit without a further argument. Test the numerical effect first.
