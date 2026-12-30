# The right ordering uses only the accepted rows

06:05 UTC. Strengthen the estimate to
\[
  \sum_i w_i\le (3/2)^r+3r/4
\]
when the norm bit is determined by the symplectic label. When there are two bits available at each label the bound is $(3/2)^r+r+1$, to be divided by twice as many labels.

Order by increasing $k_i$ and take a greedy **maximal independent set** $I$. If its projection has affine dimension $t$, its rows span dimension at most $t+1$ after translating a member to the origin. Keep a greedy basis only on the accepted rows. Every rejection has an earlier neighbor among the retained rows, so charge to one such row. The total rejected weight charged to any basis row is at most its degree times its own weight. This is at most one, and in the single-bit case it is at most $3/4$ since $q$ is a quadratic form in $k_i$ bits and at most three quarters of its values are one. That fact follows by splitting off a hyperbolic or elliptic plane when the polar form is nonzero and considering the four values over it, and by linearity otherwise.

Apply the earlier witness argument to $I$. The all-zero pattern contributes at most the maximum weight $w$ in $I$, so its total is at most $(3/2)^t-1+w$. In the one-bit case the first accepted vertex has weight $w$ and its degree times its weight is at most $1-w$, since the zero difference is unavailable. Thus the remaining $t$ rows add at most $3t/4$. This proves the improvement even if the first row is zero and skipped. In the two-bit case discard the saving of $1-w$. At $r=6$ the one-bit bound is $15.890625$, passing the target 16 at grid covolume $1/16$.
