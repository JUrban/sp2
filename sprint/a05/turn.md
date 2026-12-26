# A turn estimate from the inverse hinge Gram matrix

In dimensions $n=5,6,7$ a Voronoi two-face has at most four vertices of squared radius at most $H_n$, with
$$
 H_5=1.736,\quad H_6=1.7888,\quad H_7=1.824 .
$$
No interval subdivision is needed.

Indeed consider a vertex of squared radius $q\le H_n$ and its dual simplex as in [the flag geometry](../../flags/README.md). Place the vertex at the origin. Write $h=n-1$, $\delta=2-q$, and $y_1,\dots,y_h$ for the hinge sites dual to the two-face. The two remaining simplex sites are $P,P'$. Let $O$ be the hinge circumcentre with barycentric coordinates $\pi_i$. The hinge squared radius is $b$. Put $d=2-b$ and $s^2=|O|^2=q-b=d-\delta$. Then
$$
 0.176\le \delta<d\le2/h,\qquad
 \max_i\pi_i\le A/2,\qquad A=1-(h-2)d/2\ge 2/h .
$$
The last weight estimate follows because every $\pi_i\ge d/2$, and the weighted degrees
$$
 \pi_i(\pi_i-d/2)=\sum_{j\ne i}\pi_i\pi_j(|y_i-y_j|^2-4)/4
$$
of a nonnegative undirected graph satisfy that the largest is at most the sum of the others. For $i$ attaining the maximum weight, divide this inequality by $\pi_i$ and bound each $\pi_j/\pi_i$ by one. This gives $\pi_i-d/2\le\sum_{j\ne i}(\pi_j-d/2)$ and hence the estimate.

The hinge vectors are linearly independent. In fact all $n+1$ simplex vectors together have rank $n$ and their unique dependence up to scaling uses strictly positive weights. The Gram matrix $G$ of the hinge vectors thus has positive definite inverse $M$. Its off-diagonal entries before inversion are at most $-\delta$. Hence $M$ is entrywise nonnegative. To see this, if $Gz\ge0$ coordinatewise and $z=z^+-z^-$ has negative part $z^-\ne0$, then $(z^-)^T Gz<0$ by disjoint supports and positive definiteness.

Since $O$ is perpendicular to the hinge differences, $G\pi=s^2\mathbf1$. Moreover $G\le 2I-\delta\mathbf1\mathbf1^T$ entrywise, so $GM=I$ gives
$$
 M_{ij}\ge\frac\delta2\sum_k M_{kj}
 =\frac{\delta\pi_j}{2s^2}\ge\frac{\delta\pi_i\pi_j}{A s^2}.
$$

Write the scalar products $-P\cdot y_i=\delta+e_i$ with $e_i\ge0$, and $t=\sum\pi_i e_i$. Use primed notation for $P'$. The two-face plane is spanned by $O/s$ and a unit vector perpendicular to the span of all hinge vectors. The components of $P-O$ in this plane along those directions are $-(d+t)/s$ and a signed number of magnitude $u$. The corresponding magnitude for $P'$ is $u'$. These two transverse components have opposite signs, since $P\cdot P'\le-\delta$ whereas the projections onto the hinge span have nonnegative scalar product. In fact
$$
 uu'\ge\delta+(\delta\mathbf1+e)^TM(\delta\mathbf1+e')
 \ge \frac\delta{s^2}(d+t+t'+tt'/A).
$$
The projected vectors of $P-O$ and $P'-O$ are the outward normals to the two edges meeting at the vertex. Thus the exterior turn of the polygon is $\beta+\beta'$ with
$$
 \tan\beta=\frac{su}{d+t},\qquad
 \tan\beta'=\frac{su'}{d+t'} .
$$
These are also the incidence angles at $O$ by the right triangles with edge pivots.

By Cauchy–Schwarz, $\delta+t=-P\cdot O\le\sqrt{q(d-\delta)}$. Direct substitution of $q=H_n,d=2/h$ in this upper bound gives $0\le t<2/5$ in each dimension, and likewise for $t'$. Consequently
$$
 \frac{h-2}{2A}\frac{tt'}{d+t+t'}
 \le\frac{6(2/5)^2}{0.176+4/5}<1 .
$$
Here the fraction involving $t,t'$ is increasing in each. Using
$$
 d+t+t'+tt'/A-\tfrac h2(d+t)(d+t')
 =(1-hd/2)\left(d+t+t'-\frac{h-2}{2A}tt'\right)\ge0
$$
now gives $\tan\beta\tan\beta'\ge h\delta/2\ge0.528>5-2\sqrt5=\tan^2(\pi/5)$. If the turn is less than $\pi/2$, its tangent is at least that of $2\arctan\sqrt{\tan\beta\tan\beta'}$ by arithmetic–geometric mean. In either case the turn exceeds $2\pi/5$. This proves the claimed count by summing turns.
