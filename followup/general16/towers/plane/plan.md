# Can we free a whole plane?

December 30, 01:00 UTC. In dimension 16 take full $D_{14}$ layers at arbitrary locations in a common plane. Normalize minimum squared distance to eight and scale each checkerboard to $2D_{14}$. The target projected number density is eight occurrences per unit area.

The most direct extension of the [height kernel](../line/README.md) runs into trouble. Writing $s,t$ for the squared planar coordinate gaps, the horizontal constant term $A(\sqrt{s})A(\sqrt t)$ cannot work by itself since it is positive when both gaps are large and nonintegral. The horizontal average has to be nonpositive there. Writing $Y=\sum \cos^2(\pi x_i/2)$ and $E=Y^2-\sum \cos^4(\pi x_i/2)$, one can instead try
$$
 L(\sqrt{s})L(\sqrt t)(E-(5+s+t)Y).
$$
It has the intended zeros on binary positions at planar squared distances $0,1,2$ but is positive for certain odd checkerboard displacements and planar squared distances just above four. It also loses a factor $16/15$ in the constant. Look for an argument with three projected locations.

## Full levels

At each planar location consider a bundle of eight copies of $2D_{14}$ in a common frame. The individual translations are arbitrary, but internally each bundle is on a binary grid by maximality. With the axes fixed, a target displacement $x$ has an intrinsic distance
$$
 b_*(x)=\min_{p\in\mathbb Z^{14},\ \sum p_i\ {\rm odd}}\|x-p\|_\infty.
$$
After shifting the bundle so one occurrence is $2D_{14}$, the expected inequality is
$$
             \operatorname{dist}(x,\text{bundle})^2\le7-b_*(x).
$$
This suffices for the bound over a plane in common axes. Around any triangle, the three nearest odd vectors sum to a nonzero integer vector. Thus the three projected squared lengths truncated at two sum to at least four, and individually are at least one. The Delaunay cotangent argument of [the planar extension proof](../../../../geometry/planar-extension.md) should now give at least one unit of area per bundle.

### Proof of the proposed inequality

Take the nearest integer vector $c$ to the target, absolute errors $a_i$, $b=\max a_i$, $S=\sum a_i^2$. The eight parity difference words have balanced columns, mutual distance eight and mean weight seven. If the minimum weight is even, $b_*=1-b$, otherwise $b_*=b$. For one difference word with support $I$, weight $k>0$, set $l=\sum_I a_i$. Its cost is at most
$$
 k+S-2l+4\min_I a_i\ \le\ k+S-(2-4/k)l.
$$
For $k=0$ the cost is at most $4-4b+S$.
The cases of minimum zero to four follow by $S\le 14 b^2$ or summing on the agreeing coordinates only.

* If the minimum is five and occurs twice, the two supports leave just five coordinates uncovered and their averaged charge there gives a bound $5+5/4$. For a single five, take weight $3/8$ on that word and equal weights on the remaining seven. Every coordinate has total charge at least $1/2$, using $4(5/56)(10/7)>1/2$ on the complement, so the bound is just the average weight, less than $13/2$.
* For minimum six choose any four such words. They exist by the mean and parity, and their pairwise intersections have size two. If $r$ counts their incidences on a column, the possible uncharged error after averaging is at most $b(1/2-r/3)_+\le b(r-2)(r-3)/12$. The right side sums to $b$ by the two moments.
* For minimum seven all words have weight seven. Choose the four differing at the coordinate of largest error. Outside that coordinate there are four sets of six with pairwise intersection two. Their parity correction can use any of the six. Now the same quadratic estimate sums to $b/2$ on the remaining thirteen coordinates. On the chosen one the cost decreases by $2b-b^2\ge3b/2$.

The proof no longer requires enumerating any codes. The exploratory enumeration of the four normalized twofold triple systems, and a linear program with $a_i^2\le a_i/2$, suggested what averaging to try. The planar conclusion still needs fully occupied bundles. Study arbitrary frames, smaller bundles and individual occurrences.
## Independent frames, 01:04 UTC

A different route now appears to handle all orientations, even independently within each bundle. Only triangles of projected points are needed for which two edges out of one layer have squared lengths $1+a,1+b$ with $a,b<1/4$ and $a+b<1/3$. Otherwise the Heron determinant is already large enough. A target $x$ with distance squared at least $7-a$ from a full bundle $A$ should then lie within $a$ of a genuine deep hole.

* Write $G_i=b_i+U_i\mathbb Z^{14}$ for the eight cubic grids. They all contain $A$ by the sharp equality theorem at one level. Their coordinate axes are balanced between the two shifts modulo two. For a target in the $i$th frame, write $t_j$ for the absolute coordinate residuals mod two, $w=1-\max t$, $Q=\sum t^2$, $e_i=\operatorname{dist}(x,G_i)$. Then $D_i\le Q+4w$ is the upper estimate on squared distance to that constituent. For $D_i\ge27/4$,
$$
 (1-w)(\sum t_j-D_i)\ge \tfrac{11}4 w+\tfrac12\sum_j(\min(t_j,1-t_j)-w)_+\ge e_i/2.
$$
This follows by subtracting the parity term and using $t(1-w-t)\ge(\min(t,1-t)-w)_+/2$. Thus $\overline e_i\le2a$. Choose a closest grid point $p$ of one of the grids with $e=|x-p|\le2a<1/2$.
* All distances squared from $p$ to the bundle are integers of the same parity. In the $j$th frame $p$ has half-integral coordinates, with $h_j$ half-odd entries a multiple of four. If $p$ has even parity, either some squared distance is at most four, or the centers at squared distance six contain $p$ in their convex hull. In the latter case the only issue is the case $h_j=4$ on all eight grids. The nearest vectors can be averaged first over parity-constrained signs on five integral odd entries, then by cancellation across the shared axes on the four half-odd entries. The former case with squared distance four is also enough since $(2+1/2)^2<27/4$.
* For odd parity a squared distance below seven must be at most five. A difference of squared norm five can be averaged on its odd integral entries. This leaves a vector of norm at most $\sqrt{h_j}/2$, or smaller if a parity correction on a half-odd entry was needed. For $h\le8$ this suffices since $e<1/2$. For $h=12$, $e_j\ge\sqrt3-e$ and the mean estimate improves $e$ to below $2/5$. So the closest grid point is a true deep hole. All eight coordinates lists there have seven odd integers and seven even. One frame sees at least half the squared error on odd coordinates. Taking the best parity-constrained signs among those seven gives $a\ge\sqrt2 e-e^2$, and hence $e\le a$.
* All sites of another full bundle $B$ across the first short edge must be within $a<1/4$ of odd vertices in a fixed frame of $A$. Each constituent lattice then projects trivially modulo the unit grid, since no nontrivial circle subgroup has a coset in an interval shorter than $1/2$. Relative frames have half-integral entries. Thus all differences of sites in $B$ are half-integral in the chosen frame of $A$. The correcting shift is common to the entire bundle since it varies by less than $1/2$. Likewise for $C$. Corrected $B,C$ have only even squared distances between them, hence some squared distance at most six. Use the same convex-hull argument on that pair and undo the two shifts. The original third horizontal squared distance is at most $6+(a+b)^2$, yielding the reference area bound.

The resulting proof needs no code enumeration, no equality hypothesis on the arrangement of bundles and no lattice bound.
