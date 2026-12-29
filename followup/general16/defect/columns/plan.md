# Can we reach ten by counting first entries?

Question after the [11.6 proof](../shorter/README.md). Test the full contact rule
$$
 x\cdot y\in[-4,-1]\cup\{0,1,2\}
$$
using weighted first entries. All products involving a member of an opposite pair are integral. The [ordered argument](../order/README.md) bounds the number of unpaired rows marking any column by 64. Use rows and columns both indexed by the unpaired vectors.

Order by decreasing height in one random direction. A row is marked if it comes first among the nonintegral entries of at least one column. For a fixed row $x$, let $b_y\ge0$ be a score on a column $y$ with $-x\cdot y\in(1,2)$. Put $J=\sum b_y$. Let $I$ be the sum of $b_y$ over these columns and all earlier rows $z$ with $z\cdot y<-1$. Then
$$
 \mathbf1_{\rm marked}(x)\ge 2(J-I)-J^2 .
$$
Indeed without a mark $I\ge J$, and otherwise complete a square. Take the weights to depend on the pair product and both heights. The right side needs only pair and triple data averaged over random directions. For fixed data the best weights solve a nonnegative quadratic program. Overcounting earlier rows with integral products can be avoided at $-2,-3$ if the continuous extension is treated separately. The constant-weight integer refinement of this is in the ordered paper.

* A first diagnostic with a common cap threshold predicts over a hundred marked rows for the first sampled optimizer at large size. Reoptimizing the triple masses largely absorbs this. Also, excluding every nonintegral pair in the troublesome interval sharing a common contact within the star has little effect.
* Try the individual weights and separate charges for small denominators before building any continuous verifier. Check the criterion on intermediate sizes of the unpaired set. If necessary use an independent equation on the paired set as well.
* The goal is a sufficient bound on contact pairs to apply the two-shell comparison. All tests are local here. Even success would still require the short-distance rule below ten.
