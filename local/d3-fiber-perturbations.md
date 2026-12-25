# A neighborhood of lattice shapes for the five-dimensional fiber bound

Work with center separation $\sqrt2$ and let $G$ be a positive definite real symmetric $3\times3$ matrix. Let $T$ be an invertible linear map with $T^{\mathsf T}T=G$. The fiber lattice is $TD_3$, with covolume $2\sqrt{\det G}$.

**Theorem.** There is an open neighborhood $\mathcal U$ of the identity in the positive definite matrices such that the following holds for all $G\in\mathcal U$. If $TD_3$ has minimum distance at least $\sqrt2$, every five-dimensional packing invariant under a fixed copy of this fiber lattice has upper density at most $\pi^2\sqrt2/30$. For any fixed $G\ne I$ in that neighborhood, the bound is strict, uniformly over the placements of the fibers.

The shifts and the planar projected set can both be nonperiodic. The proof uses the [sharp bound for undeformed D3 fibers](d3-fibered-packings.md) and its reference-triangle equality cases.

## Reference triangles under perturbations

Define $d_G(t)^2=\min_{z\in D_3}(t-z)^{\mathsf T}G(t-z)$ for $t$ in $\mathbb R^3/D_3$. The reference squared sides for a shift triple are $q_{ij}=2-d_G(t_i-t_j)^2$. For $G$ near $I$, these are in $[1-o(1),2]$ uniformly, since $d_I(t)^2\le1$ and $d_G(t)^2\le\|G\|d_I(t)^2$. Their square roots therefore form nondegenerate triangles, and the covering radius of the fibers is smaller than $\sqrt2$, so each projected point carries just one fiber coset. The separation condition bounds the physical squared edge lengths by the $q_{ij}$ from below. Define

$$F(a,b,c)=2(ab+bc+ca)-(a^2+b^2+c^2),\qquad
f(G)=\min_{t_1,t_2,t_3}F(q_{12},q_{23},q_{13}).$$

The torus is compact, and the distances are jointly continuous in $G,t$. This follows, for example, by choosing bounded lifts and minimizing over a uniformly finite set of lattice points for $G$ near $I$. Thus $f(G)$ is attained and is continuous. Each reference triangle has area at least $\sqrt{f(G)}/4$. The same Delaunay summation and rectangular periodization as in the undeformed argument bound the upper planar center density by $2/\sqrt{f(G)}$. The upper five-dimensional center density is bounded by $1/\sqrt{f(G)\det G}$ using the fiber covolume. We show that $f(G)\det G>4$ for the nearby admissible $G\ne I$.

Put $B=G-I$, $\epsilon=\|B\|_F$, $\tau=\operatorname{tr}B$ and $a_0=\min_i B_{ii}$. Admissibility of the six root directions $e_i\pm e_j$ gives $B_{ii}+B_{jj}\ge2|B_{ij}|$ for all different $i,j$. These three nonnegative pair sums total $2\tau$, so $|B_{ii}|\le\tau$ and $|B_{ij}|\le\tau$. Hence $\tau\ge\epsilon/3$ and $a_0\le\tau/3$. Also $\det G=1+\tau+O(\epsilon^2)$.

## Behavior near deep and shallow shifts

At $G=I$ the origin-nearest vectors of a lift of the deep-hole class $h=(1,0,0)\pmod {D_3}$ are $\pm e_i$. For either shallow-hole class, the four origin-nearest vectors are the vertices of a regular tetrahedron with coordinates $\pm1/2$. They have sum zero and average outer product $I/4$. For both types the origin lies in the interior of the convex hull of these nearest vectors.

Write $t=t_0+r$ near one of these hole classes with $r$ small. Minimizing over just the original nearest vectors $v$ gives the upper estimate

$$d_G(t)^2\le\min_v (v+r)^{\mathsf T}G(v+r).$$

At either type of hole $\min_v \langle v,r\rangle\le-c|r|$ for some $c>0$ because the convex hull contains a ball about zero. Expanding the last estimate, absorbing $|r|^2$ into the linear term for small $r$, and bounding the $B$ terms gives, uniformly near that class,

$$d_G(t_0+r)^2\le d_I(t_0)^2-c'|r|+O(\epsilon)$$

with $c'>0$. We will also use more precise upper estimates for sequences with $r=O(\epsilon)$. At the deep hole, average over the pair $\pm e_i$ for an $i$ attaining $a_0$. At a shallow hole, average over all four nearest vectors. The linear terms in $r$ cancel, giving, respectively,

$$d_G(h+r)^2\le1+a_0+O(\epsilon^2),\qquad
d_G(t_0+r)^2\le 3/4+\tau/4+O(\epsilon^2).$$

## Strictness of the density bound

Suppose a sequence of admissible $G\ne I$ converges to $I$ and violates $f(G)\det G>4$. Choose a minimizing shift triple for each $G$ and pass to a subsequence so that the shifts converge. Since $f(I)=4$, the limiting shift triple must be one of the undeformed equality triples. Relabel its squared reference sides in the order $(1,5/4,5/4)$ or $(1,1,2)$, as appropriate.

In the first case, one shift difference limits to $h$ and the other two limit to shallow-hole classes. Write $r_1,r_2,r_3$ for the small residuals at the limits of these differences, and $R=\max_i|r_i|$. If $R/\epsilon$ is unbounded, take a subsequence on which it tends to infinity. Each reference square is bounded from below by its limiting square plus $c'|r_i|-O(\epsilon)$ by the preceding estimates. The three partial derivatives of $F$ are bounded above and bounded away from zero in a neighborhood of $(1,5/4,5/4)$, so $f(G)\ge4+c_1R-O(\epsilon)$ for some $c_1>0$. This contradicts $f(G)\det G\le4$ on that subsequence. Otherwise $R=O(\epsilon)$. Using the deep and shallow upper estimates and monotonicity in the same neighborhood gives

$$f(G)\ge 4-3a_0-\tau-O(\epsilon^2).$$

Here the three partial derivatives at $(1,5/4,5/4)$ are $3,2,2$. Hence

$$f(G)\det G\ge4+3(\tau-a_0)-O(\epsilon^2)\ge4+2\tau-O(\epsilon^2)>4$$

for sufficiently small $\epsilon$, another contradiction.

In the second case, two shift differences limit to $h$ and their difference limits to zero. Write $r_1,r_2$ for the small residuals from $h$, so the third difference has a representative $r_1-r_2$, after orienting the two differences from their common endpoint. Put $R=\max\{|r_1|,|r_2|\}$. The first two reference squares are bounded below by $1+c'|r_i|-O(\epsilon)$ and the third is $2-O(R^2)$. The first two partial derivatives of $F$ remain positive near $(1,1,2)$. The lower estimates on the first two variables and the $O(R^2)$ error in the value of the third imply $f(G)\ge4+c_2R-O(\epsilon+R^2)$ for some $c_2>0$. This again contradicts $f(G)\det G\le4$ if $R/\epsilon$ is unbounded. For $R=O(\epsilon)$, the first two squares are at least $1-a_0-O(\epsilon^2)$ and the third differs from two by $O(\epsilon^2)$. The corresponding partial derivatives at $(1,1,2)$ are $4,4,0$, so

$$f(G)\det G\ge4+4\tau-8a_0-O(\epsilon^2)\ge4+\tfrac43\tau-O(\epsilon^2)>4.$$

Every convergent subsequence of minimizing triples falls in one of these two cases. The contradictions prove the existence of the stated neighborhood. This argument gives a qualitative neighborhood without a numerical radius.
