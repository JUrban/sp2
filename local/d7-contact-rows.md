# Exclusion strips around shortest contact rows in the planar D7 projection

Work with complete parallel $D_7$ fibers and center separation $\sqrt2$. Allow arbitrary continuous torus shifts over the plane. The minimum projected separation is $1/2$, attained only for pairs whose shifts differ by one of the half-integer classes $\pm w$, where $w=(1/2,\ldots,1/2)$. This follows from the covering radius $\sqrt{7/4}$ and its two equality classes, by coordinatewise rounding.

**Theorem.** Four consecutive evenly spaced points of step $1/2$ on a planar line exclude all other projected points at perpendicular distance less than one whose projection onto the line falls on the middle segment. In particular any packing formed by entire projected rows of step $1/2$ has upper number density at most one in dimension nine, attained by the [rectangular construction](d7-four-shift-fibers.md). The shifts of all fiber cosets outside a contact row may otherwise be arbitrary.

## Reference lengths to the four sites

Write $h=2w\pmod {D_7}$, the odd integer class. Consecutive shortest contacts along a row must have the same shift increment, $w$ or $-w$. Otherwise the first and third shifts agree, while their projected distance is one, less than the required $\sqrt2$ for coincident fiber shifts. Up to reflection of all fiber coordinates we can take the row increment to be $-w$.

Set the four projected sites at $-1/2,0,1/2,1$ on the horizontal axis, with shift zero at the second. By reflecting the horizontal line about $1/4$ if needed, after common fiber translation and possibly another fiber reflection, it suffices to consider an additional projected point with horizontal coordinate $f\in[0,1/4]$ and signed perpendicular coordinate $y$. Write $t$ for its shift, and put $a_i$ for the magnitudes of its coordinatewise rounding residuals. Define

$$l=\min_i a_i,\quad m=\max_i a_i,\quad Q=\sum_{i=1}^7a_i^2,\quad Q'=\sum_{i=1}^7(1/2-a_i)^2.$$

The two shifts $t,t-h$ have squared distances $Q,Q+1-2m$ to zero in the torus, in some order. Adding or subtracting $w$ makes each coordinate rounding residual magnitude $1/2-a_i$, and the two rounded integers have opposite parity, because $2w=h$. Thus $t+w,t-w$ have squared distances $Q',Q'+2l$ in some order.

For the first pair of squared distances, assign the larger one to the nearer site in the planar comparison, at horizontal distance $f$, and the smaller one to the farther site at horizontal distance $1-f$. This is a relaxation, since it minimizes the maximum of the two lower bounds on $y^2$. Likewise for the other pair, assign the larger to the site at horizontal distance $1/2-f$ and the smaller to the site at distance $1/2+f$. Thus if $y^2<1$, the four comparisons require

$$Q>2\max\{f,m\}-f^2,\qquad
Q'>3/4-f-f^2+2\max\{0,f-l\}.$$

For example, the first two lower bounds are $Q+1-2m>1-f^2$ and $Q>1-(1-f)^2$. The other two give the displayed threshold for $Q'$.

## The four comparisons are incompatible

Set $M=m+l$. Each $a_i^2\le M a_i-ml$, since $l\le a_i\le m$. Also $Q'=Q-\sum a_i+7/4$. Consequently

$$(1-M)Q+M Q'\le 7M/4-7ml.$$

The strict lower bounds on $Q,Q'$ contradict this as soon as the following function is nonnegative:

$$J=2(1-M)\max\{f,m\}-f^2+M(-1-f+2\max\{0,f-l\})+7ml.$$

For $f\le l$, this expression is decreasing in $f$. At $f=l$ its value is $(m-l)-2(m-l)^2\ge0$, using $m-l\le1/2$. For $l\le f\le m$, it is a concave quadratic in $f$ with the same value $(m-l)-2(m-l)^2$ at both endpoints. Finally, for $m\le f\le1/4$, its derivative is $2-2f-M\ge1$ because $M\le1/2$. This gives the same lower bound from $f=m$ and proves the exclusion for $y^2<1$.

An entire row therefore excludes a strip of perpendicular radius one around its line. Any other full row must be parallel, since a nonparallel row crosses this strip and has a projected point within $1/4$ of the crossing. Parallel rows are separated by at least one, since a closer row would lie entirely in the exclusion strip. A planar square of side $L$ thus contains at most $(L+O(1))(2L+O(1))$ projected centers in axes parallel to the rows. The planar upper number density is at most two and the full upper number density at most one, as each fiber has covolume two.
