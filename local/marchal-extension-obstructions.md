# Constraints on a direct extension of the four-dimensional local method

With unit balls, normalize the center separation to two. Jaswal's four-dimensional argument couples an inequality for Voronoi cells truncated at radius $\sqrt2$ to a local bound $\sum_{y\ne x}K(|y-x|)\le24$, for a nonnegative radial weight with $K(2)=1$. The weight is positive for $2\le s<2.572729\ldots$. The packing $\sqrt2D_4$ attains both bounds. [Jaswal, §§1.2, 1.5 and Lemma 2.2](../papers/jaswal-sphere-packing-dimension-4.pdf).

## A forced cutoff for any local bound with the root-system budget

Let $R$ be a set of $N$ vectors of length $\sqrt2$ with pairwise distances at least $\sqrt2$. Start with the center at the origin and the contacting centers $\sqrt2 R$. If $u$ is a unit vector and $M=\max_{v\in R}\langle u,v\rangle$, every additional center $su$ with $s\ge\max\{2,2\sqrt2 M\}$ is compatible with this configuration. Indeed,

$$|su-\sqrt2v|^2=s^2+4-2\sqrt2s\langle u,v\rangle\ge4.$$

A universal local inequality $\sum_{y\ne x}K(|y-x|)\le N$ with $K\ge0$ and $K(2)=1$ therefore requires

$$K(s)=0\qquad\text{for all }s\ge\max\{2,2\sqrt2 M\}.$$

The following choices give explicit cutoff constraints.

| Contact configuration | Budget $N$ | Direction $u$ | $M$ | Forced zero from |
| --- | ---: | --- | ---: | ---: |
| $D_5$ | 40 | $(1,1,1,1,1)/\sqrt5$ | $2/\sqrt5$ | $4\sqrt{2/5}$ |
| $E_6$ | 72 | $(e_6+e_7+e_8)/\sqrt3$ | $\sqrt3/2$ | $\sqrt6$ |
| $E_7$ | 126 | $(e_1+\cdots+e_6)/\sqrt6$ | $2/\sqrt6$ | $4/\sqrt3$ |

For $D_5$, the roots are $\pm e_i\pm e_j$, $i\ne j$. For the other rows, realize the roots in the eight-dimensional set consisting of all $\pm e_i\pm e_j$ together with all vectors $(\pm1/2,\ldots,\pm1/2)$ with an even number of minus signs. Its vectors have length $\sqrt2$ and distinct vectors have dot product at most one. For the half-integer vectors this follows from even Hamming distance, and for pairs including an integer vector it follows by inspecting its two nonzero coordinates.

- Intersect with $x_6=x_7=x_8$ for the $E_6$ row. There are 40 integer roots supported on the first five coordinates and 32 half-integer roots, 16 for each common sign in the last three coordinates. The maximum in the indicated direction is attained by taking three positive signs there.
- Intersect with $x_7+x_8=0$ for the $E_7$ row. There are 60 integer roots supported on the first six coordinates, two integer roots supported on the last pair, and 64 half-integer roots. Each half-integer root has an odd number of minus signs in the first six coordinates, whose sum is thus at most two. The integer roots supported on the first six coordinates attain the same maximum two for that sum.

All three thresholds are below $2.572729$. For example, the largest threshold $4\sqrt{2/5}$ is smaller than $2.53$, as its square is $32/5<2.53^2$. Thus the original weight violates each proposed local bound, regardless of the volume inequality. Any replacement with those budgets must also prove the corresponding kissing-number upper bound, since $N+1$ touching centers would each count one.

## The four-dimensional truncation argument already changes in dimension five

The packing $\sqrt2D_5$ has an empty hole centered at $q=(1,1,1,1,1)/\sqrt2$ of radius $\sqrt{5/2}$. Every center is of the form $\sqrt2z$ for an integer vector $z$ with even sum, and each coordinate contributes at least $1/2$ to the squared distance from $q$. Equality occurs at each of the 16 allowed vertices of the unit coordinate cube. As $\sqrt{5/2}>\sqrt2$, truncating Voronoi cells at $\sqrt2$ discards a neighborhood of this hole even in the candidate extremizer.

Increasing the cutoff to cover this hole loses the affine-independence lemma used for the four-dimensional flags. The center $\sqrt2 e_1$ has ten nearest packing centers $\sqrt2(e_1\pm e_i)$, $1\le i\le5$, all on a sphere of radius $\sqrt2$. They are mutually separated by at least two and affinely dependent, so any cutoff large enough for $q$ includes them strictly in the range of radii where the four-dimensional lemma requires affine independence. A direct extension must account for such nonsimplicial cells or recover the volume outside a smaller truncation radius.

## A three-dimensional Delaunay edge can have negative total stiffness weight

The planar reference-triangle argument uses the nonnegative sum of the two opposite cotangents at a Delaunay edge. In three dimensions its simplex tensor identity still has a finite-element form. For a tetrahedron $T$ of volume $V_T$ with vertices $v_i$ and barycentric coordinate functions $\lambda_i$, put $w_{T,ij}=-V_T\nabla\lambda_i\cdot\nabla\lambda_j$. Then

$$\sum_{i<j} w_{T,ij}(v_i-v_j)(v_i-v_j)^{\mathsf T}=V_T I_3.$$

This follows by expanding the left side, using $\sum_i\nabla\lambda_i=0$ and $\sum_i v_i\nabla\lambda_i^{\mathsf T}=I_3$. In this setting the sum of the weights at an interior Delaunay edge need not be nonnegative.

Take the two endpoints $u=(0,0,-3/4)$ and $v=(0,0,3/4)$ and the four equatorial points $(\pm1,0,0),(0,\pm1,0)$. The four tetrahedra incident to $uv$, one for each consecutive pair of equatorial points, are Delaunay. For the pair $(1,0,0),(0,1,0)$ the circumcenter is $(7/32,7/32,0)$, and each of the two remaining equatorial points is strictly farther from it than the four tetrahedron vertices. Rotation gives the other three empty spheres. These tetrahedra fill a neighborhood of the relative interior of the edge $uv$ in their union, so there are no other incident tetrahedra in this decomposition.

In the first tetrahedron $\lambda_u=(1-x-y-4z/3)/2$ and $\lambda_v=(1-x-y+4z/3)/2$. The volume is $1/4$ and $\nabla\lambda_u\cdot\nabla\lambda_v=1/18$. Each of the four contributions to the edge weight is $-1/72$, giving total $-1/18$. Repeating the six-point motif with a sufficiently large cubic period preserves the four strict empty circumspheres, so the example also occurs in periodic Delaunay triangulations. Consequently the simplex tensor identity does not by itself justify replacing physical edge lengths by smaller reference lengths in a three-dimensional Delaunay sum.

## The cutoff witnesses are optimal for the respective root neighborhoods

For each of the three root configurations $R$ above, let $P_R=\{x:\langle x,v\rangle\le1\;\forall v\in R\}$ in its own Euclidean span. The smallest support value $\min_{|u|=1}\max_{v\in R}\langle u,v\rangle$ is $1/\max_{x\in P_R}|x|$. We can show that the directions in the table realize these minima. The proof uses the following elementary observation. The feasible region of sorted magnitudes

$$a_1\ge a_2\ge\cdots\ge a_n\ge0,qquad a_1+a_2\le1$$

is a simplex whose vertices are zero, $(1,0,\ldots,0)$ and the vectors with an initial block of $j$ coordinates equal to $1/2$, for $2\le j\le n$, and the other coordinates zero. Indeed, the nonnegative successive differences of the $a_i$, with $a_{n+1}=0$, have one upper bound on a positive weighted sum.

For $D_5$, the condition $a_1+a_2\le1$ describes the sorted magnitudes of $P_R$ completely. The largest squared vertex norm in the displayed simplex is $5/4$, so it also bounds the squared norm throughout the simplex by convexity. This gives minimum support $2/\sqrt5$.

For $E_6$, let $a_1,\ldots,a_5$ be the sorted magnitudes of the first five coordinates, and $z$ the signed coordinate along $(e_6+e_7+e_8)/\sqrt3$. Among the half-integer roots with prescribed common sign in the last three entries, the maximum contribution from twice the first five coordinates is at least $L=a_1+a_2+a_3+a_4-a_5$. Choose the signs to match those of the first five coordinates, and flip the sign on the smallest magnitude if required by parity. Taking the vertical sign matching that of $z$ yields $L+\sqrt3|z|\le2$. The integer roots again require $a_1+a_2\le1$, and $L\le2$ holds on that simplex. Thus

$$|x|^2\le\sum_{i=1}^5 a_i^2+(2-L)^2/3.$$

At the six successive simplex vertices, starting with zero, the values of this convex quadratic are $4/3,4/3,5/6,5/6,1,4/3$. The maximum squared norm is therefore at most $4/3$. The point $u/(\sqrt3/2)$ from the cutoff table attains it.

For $E_7$, use six sorted magnitudes and the signed coordinate $z$ along $(e_7-e_8)/\sqrt2$. Set $L=\sum_{i=1}^5 a_i-a_6$. The restriction to the half-integer roots gives $L+\sqrt2|z|\le2$, by the same sign matching with at most one flip. The two integer roots in the last pair also give $\sqrt2|z|\le1$. Thus $L\le2$ and

$$|x|^2\le\sum_{i=1}^6 a_i^2+\min\{1,2-L\}^2/2.$$

On the simplex of sorted magnitudes, the values of $L$ at its successive vertices are $0,1,1,3/2,2,5/2,2$. On the portion $L\le1$ the squared-norm expression is convex. Its vertices are the old vertices with $L\le1$ and the intersections of the edges from the origin to the higher vertices with $L=1$. At each of these the sum of squares is at most one. For the new vertices with $j=3,4,5$ nonzero coordinates it is $1/j$, and for $j=6$ it is $6/16$. Hence $|x|^2\le3/2$ there. On the portion $1\le L\le2$ the expression is again convex. The retained simplex vertices have squared-norm bound at most $3/2$, by substitution. The new vertices at $L=1$ are covered by the preceding calculation. The only other new vertices are at $L=2$ on edges from the vertex with five nonzero coordinates to vertices below that level. At those intersections, the squared-norm expression is just the sum of squares. It is at most $5/4$ by convexity on each such edge and the norms of its endpoints. This proves $|x|^2\le3/2$ everywhere. The point $u/(2/\sqrt6)$ in the indicated direction attains this bound.

These computations also identify the first radius at which any extra center can be placed beside each complete root neighborhood. The calculation concerns the three specified root configurations.
