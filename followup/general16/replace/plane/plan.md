# Can we match two orientations by cutting the phase space?

December 29, 19:00 UTC. For the [matching problem](../match/README.md) compare $X=L$ to $t+A L$ for an orthogonal matrix $A$. At $x\in X$ put $v=A^{-1}(x-t)-x$. A match to $y=t+A(x+s)$ has length $|v-s|$. At the reverse endpoint the corresponding coordinate is $v'=x+s-y=A v+(I-A)s$. Seek a partition by regions at labels $s\in L$, each within strict distance two of its label, which still tiles after rotating each piece by $A$ around its label. Require covariance under translating all labels and positions by a lattice vector. Fractional tilings suffice. For strict uniform support, almost everywhere is enough by smoothing isotropically. A [reflection](../mirror/README.md) reduces to tiling a line.

## A tentative construction

Set $R=(I+A^{-1})/2$, $U=(A^{-1}-I)/2$. Suppose $R$ invertible, so $R^{-1}U$ is skew. Take the graph of the subgradient of
$$
 \phi(w)=\max_{s\in L}(s\cdot w-|s|^2/2).
$$
A point $(w,z)$ on the graph uses a convex combination $z$ of nearest labels to $w$. Test the two parametrizations
$$
                v=R w-U z,\qquad v'=AR w+AU z .
$$
On ordinary Voronoi pieces with $z=s$ these have the required rule. The displacement is safely below two. On the pieces associated with faces, the two signed Jacobians should agree by skew symmetry restricted to the span of the differences of nearest labels. Odd-dimensional Delaunay cells have zero contribution. Check a.e. coverage and multiplicity one, for instance by a degree argument with a strictly monotone regularization.

For a rotation in one plane the uncovered part would come only from Delaunay polygons (two-dimensional cells), on which a switch of label $s$ would require sending $z$ to $2s-z$ in the moving coordinates. Reflection about a polygon vertex cannot do this within the polygon. Try an alternating path through matched regions, a coarser power diagram admitting interior labels or a factorization into shears with strip choices of labels. This remains a proposal. A two-copy matching would still leave arbitrary separated sets open.
