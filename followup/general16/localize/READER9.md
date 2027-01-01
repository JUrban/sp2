# Ninth reader memo, January 1

## How the obstructions overlap

All 84 eight-sets previously left for stability are covered by the [overlapping midpoint proof](phases/cover/rigid/edges/README.md). For the exact overlap see the [new count](phases/cover/rigid/joint/overlaps.log). The 77 classes needing the contact midpoint in the old density proof are a subset of the 84. The other seven have affine ranks five through seven. Each of the seven has a receiver **in** the label set with a single outer phase. All their outside single-outer receivers, if any, fail the extra marking condition. Only three of the 84 are the eight points of an affine three-space of polar rank two. Cardinality eight means that containing one would require equality.

Of the 2,920 nine-sets without an even or marked receiver, 1,113 contain none of the 84 eights and only nine contain a rank-two three-space. So this is not just a list of extensions. Counting labeled sets including their multiplicities, incidences of a residual eight in a nine add to $248\cdot77099097600$. This is a useful check since the receiver property passes to subsets. Run [overlaps.py](phases/cover/rigid/joint/overlaps.py) with Python 3.10+ and assertions enabled, after the [eight](phases/cover/rigid/joint/README.md) and [nine](phases/cover/rigid/joint/more/README.md) checks.

There is also a shortcut. Once simultaneous saturation excludes squared distance five, [the new polynomial on the full grid](../sparsegrid/kiss/torus/price.pdf#page=8) gives stability directly. No ranks have to be computed for the subsequent period argument.

## Window duality

The proposed limit is correct if one uses the site fraction on $G$. No assumption of existence of a periodic optimum is necessary. For the finite induced graph on the ball $K_r$ of radius $r$, take any feasible dual weighting of mass $M$. Translate it over the grid. A packing of upper site fraction $d$ gives $dM\le1$ by summing on balls tending to infinity. Conversely the uniform dual has mass $|K_r|/\alpha(K_r)$ with $\alpha$ the maximum independent set size. The fraction $\alpha(K_r)/|K_r|$ cannot stay above the supremum of packing fractions. Indeed average translates of maximizing patterns by a uniform grid point of $K_r$ and take a weak subsequential limit. This gives an invariant random packing by the vanishing boundary fraction. Its one-site probability equals the subsequential limit of the fractions. By the reverse Fatou inequality for bounded variables, some realizations have upper fraction at least this large. Together with monotonicity this proves convergence of the fractional chromatic numbers to the reciprocal. Equivalently one can periodize large boxes cut from a packing after leaving a fixed-width boundary layer empty.

## The exact tests to try

At squared radius three the reader's proposed upper estimate on the fractional chromatic number can be tightened from about 251.2 to **248.5**. Take the [one row and sixteen columns](classstar/radius/scan/split/split.pdf#page=5) with counts $(17,256)$ and the root frame $(32,0)$. Averaging over grid symmetries with masses $240$ and $7.5$, respectively, covers all $4320$ roots and all $61440$ outer points exactly once. Add the origin separately. Thus even a perfect analysis at this radius can give no density factor below $512/497$ (about 1.03018). The [new grid theorem](../sparsegrid/marked/README.md) goes below that obstruction to 1.029653 by also using products of indicators on a larger window. The unrestricted Euclidean bound concerns a different question.

With $m_j$ counting points at squared radius $j$, the upper value $248.5$ would be attained exactly if
$$
     256m_2+15m_3\le8192 .
$$
Both positive rows force these weights by complementary slackness and averaging. At squared radius four the [five configurations](classstar/radius/scan/split/split.pdf#page=6) similarly determine a unique possible invariant optimizer at $12017/47$. The test there is
$$
   123392m_0+4096m_2+375m_3+16m_4\le192512 .
$$
Both statements with unrestricted shells are open here. A proof for the first using $16m_2+m_3\le528$ alone would still require the stronger estimate above $m_2=17$. The 528 estimate itself would yield a dual of mass $2731/11$ and a factor $2816/2731$. For the second, the [exact pair relaxation example](classstar/radius/scan/README.md) with $19,382,2280$ already violates this objective too. It is not a packing.

## Short window follow-up

[Two short shells with a frame or a dominant phase](../sparsegrid/transfer/frame/frame.pdf) proves the $248.5$ candidate inequality for arbitrary outer sites when the inner roots contain a full frame from one phase, and for arbitrary inner sites when at most three outer sites lie outside one phase. The stronger pair transfer also holds with a frame and any of its opposites or with the additional row of the 17-root example. Neither result assumes that the other shell is full.
