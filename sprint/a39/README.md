# Independent audit of dihedral transfers in dimensions five through seven

I find the proofs of [Astra 19](../a19/README.md) at `fcd12b5` and [Astra 05](../a05/README.md) at `6d1c656` sound, conditional on their stated external cropped-cell and Fourier results. I checked the latest refinements including the hinge centroid and the third reciprocal correction. The older [Astra 29 audit](../a29/README.md) covered an exterior fraction of 700 millionths in dimension seven. The checks here start again from the flag setup and use a separate numerical implementation.

| Dimension | Exterior fraction in millionths | Strict upper density from the audit |
|---|---:|---:|
| 5 | 8 | 0.504433263524814 |
| 6 | 80 | 0.400308523006598 |
| 7 | 915 | 0.316173758568578 |

Run from the root with assertions on and python-flint installed.

```sh
venv/bin/python -B sprint/a39/five_six.py
venv/bin/python -B sprint/a39/seven.py
```

The [5D and 6D log](five_six.log) and [7D log](seven.log) come from [five_six.py](five_six.py) and [seven.py](seven.py) with their common [integration code](kernel.py). These import no proof code from elsewhere in the project. I also ran the original checkers [before the latest changes](replay.log) and [after them](replay2.log), plus [Astra 19's regression tests](regression.log). The 5D and 6D verifier subsequently changed how it prints the exact products. My [final rerun](decimal.log) matched its new log exactly. The [numerical notes](numerics.md) justify the independent calculation.

## Geometry and weighting

Work in translation classes of complete Voronoi flags. Each class occurs once with its site in the period cube and once with its last vertex there. This is enough for the two different groupings. Coning a face from the point of minimum distance to the initial site still partitions it up to null sets when the pivot is on its boundary. The cones over facets containing that pivot have zero volume. For a fixed prefix through a polygon, each remaining flag is weighted by twice the area of its incidence triangle times a common nonnegative factor.

At squared vertex radius $q<2$ the nearest site displacements have strictly negative off-diagonal scalar products. Hence they are affinely independent, since separating the signs of any affine dependence would give one vector with negative squared norm. There are $n+1$ sites by the vertex rank. The point of their convex hull closest to the origin must use them all, since otherwise its scalar product with an omitted vector is negative. The same argument applies to every subset. Each projection is its subset's internal circumcentre. An outside site has squared distance at least $4-s>s$ from this point by averaging over the subset, where $s\le q$ is the squared radius. Consequently these points are the actual Voronoi pivots and every ordering of the nearest sites gives a flag. For consecutive squared radii $b,c$, the extra site vector relative to the old pivot has squared length $L\ge 4-b$. The displacement between the pivots has squared length $c-b$ and scalar product $(L-b)/2$ with the vector. Thus $c\ge b+(L-b)^2/(4L)\ge4/(4-b)$.

The flags ending at this vertex subdivide the Delaunay simplex by coning from the circumcentre. In the reverse order each facet omission has probability equal to its opposite barycentric weight. This follows by comparing pyramid heights, and remains valid after any specified earlier omissions since the corresponding heights cancel. The two omitted site vectors transverse to a hinge are outward normals to the Voronoi polygon's incident edges. Their angle is its exterior turn $\theta$. Their dual basis consists of the two gradients $G_i,G_j$ of barycentric coordinates, so the absolute area determinant of the projected vectors is $1/(g_i g_j\sin\theta)$, with $g_i=|G_i|$. It follows that the fraction of total simplex volume with this pair of omissions in either order is
$$
 g_i g_j\sin\theta\,(w_1+w_2).
$$
Here $w_1,w_2$ are the doubled incidence areas. This verifies the angular charge normalization. Both incidence triangles at a short corner have a right angle at the edge pivot. Thus their angles at the face pivot sum to the turn. All incidence angles there sum to $2\pi$ when any corner is short, since the face pivot is interior. Degenerate triangles contribute zero. A transition to a long endpoint still has an internal, orthogonal edge pivot by the short endpoint.

## The two polygon arguments

In dimensions five and six take $M,N,\psi_F$ from Astra 19. The hinge consists of the same active sites throughout the relative interior of the polygon, so the multipliers are common. The maximum of $-\psi_F(\theta)/\theta$ is $MN/(4N+5M)$ by solving for the intersection. The upper bound on the cosine gives the other term in $\delta$. With $t$ transitions the long incidences supply, after subtracting the base charge, $\delta(t\pi-\sum\beta)$ against losses at most $\delta(2\pi-\sum\beta)$. Here $t\ge2$ in a mixed face. With all corners short, summing the first branch for at most four corners or the second for at least five gives nonnegative excess.

In seven dimensions use the notation of Astra 05 §3. For $h(b)>0$ divide the excess by $\mu h(b)$. In a mixed polygon let $m$ count short corners. For $m\ge5$ their turns alone give nonnegative excess by the second branch. For $m=1$ the two payments of at least $\gamma/2$ suffice. For $2\le m\le4$ select two transitions touching distinct short corners, either at opposite ends of one nontrivial run or at two isolated short corners. Write $V_i$ and $\beta_i$ for their short surpluses and long angles. The total deficit on short corners is bounded above both by
$$
 m\gamma-V_1-V_2
 \quad\text{and by}\quad
 (K-1)\big((5-m)2\pi/5-\beta_1-\beta_2\big).
$$
The second bound uses the angle sum at the interior face pivot. For two choices $A_i=2\gamma-V_i$ the first bound suffices. For one $A_i$ and one $B_j$ it suffices if $m\le3$ because $B_j\ge\gamma$. For $m=4$, $B_j$ alone covers the second bound and the other payment is nonnegative. For two choices $B_i$ the first bound works when $m=2$, the second when $m\ge3$. The floor $\gamma/2$ can only help each comparison. This proves independent selection of the cheaper payment on each incidence, including a polygon whose two selected incidences share a long endpoint. A zero hinge factor needs only $T\ge P$.

## Angular estimates and the new edge discount

With $t=1-q/2$, the relations $A\lambda=t\mathbf1$, $B=A^{-1}$ and $G=YB/2$ give the stated gradient Gram formula. Entrywise positivity in the weak sense follows by applying the Neumann series in the maximum norm with coordinate weights $\lambda_i$. Inverting the two-unit-normal Gram matrix gives $q-b\ge2(\lambda_i/g_i)(\lambda_j/g_j)/(1-z)$ for $z=\cos\theta$. Since $g_i g_j z\le\lambda_i\lambda_j/(2t)$, this gives the asserted cosine bound even for $z\le0$. I also checked the equality example in `a424e02`. Two disjoint positive excess edges give two independent blocks in $A$, equal opposite heights and zero inverse entry between the extra sites. The separation estimate for outside sites above preserves the configuration during periodic saturation.

For the sine estimate the second branch uses monotonicity of sine between $\theta$ and $2\pi/5$, with the sign reversed for the reversed integral. The first uses $z-\sqrt{1-z^2}\arcsin z$, increasing and zero at zero. Its derivative on $0\le z\le\gamma$ is at most $z^2/(1-\gamma^2)$. This justifies $e$ and the resulting positive part. The row maximum argument on $B_{ij}/\lambda_i$ bounds $t^2 B_{ij}/(\lambda_i\lambda_j)$ by $\max_{v\ge1}(v-1)/(v(2v-1))=3-2\sqrt2$. Subtracting $\rho B_{ij}/2$ in the positive-cosine bound is therefore valid. The upper trace estimate follows separately from the diagonal recursion and concavity of $v/(v+u-t_y)$. Both trace endpoints are needed if the coefficient changes sign.

For the five- and six-dimensional edge comparison, let $h=n-1$ and fix an edge with excess $d$ and endpoint weight sum $m$. Let $I$ be the remaining indices. With $X=t\operatorname{diag}(1/\lambda)$ the Laplacian comparison is
$$
 0\preceq C=A-X\preceq 2(u-t)X/t .
$$
It follows by summing squared differences with weights $\lambda_i\lambda_j D_{ij}/4$. The scalar secant bound on $(1+s)^{-1}$ over this spectral interval yields the stated inverse inequality. On the indicator of $I$, the correction is precisely the crossing weight $W$ divided by $2t(2u-t)$ in the bound on $|\sum_I G_i|^2$. The endpoint degree sum minus twice the internal weight gives $W\ge m(m(4-d)/8-t)_+$. For the other term, $\sum_I G_i\cdot y_i=h-1+m$ gives the needed lower bound by Cauchy. These prove the $L(m,d)$ inequality with $t_x$ in the subtracted part of the positive term.

The sum of degrees away from the endpoints is at most $(t+2u-m)(2u-m)$ by concentrating their excess above $t$. Subtracting this from $m^2/2-tm$ gives at most $m^2d/8$. Thus the quadratic restricting $m$ has the stated sign and decreases up to $2u$. For the new centroid estimate write $S$ for the sum of hinge vectors centred at their circumcentre, $P$ for the endpoint sum. Then
$$
 |S|^2=h^2(b-b_0)-F,\quad |P|^2=4b-4-d,\quad
 S\cdot P\le2h(b-b_0)-d .
$$
The last inequality counts the edge excess at both endpoints. With $b_*=U(U(y))$ and lower edge endpoint $d_*$ this proves
$$
 F\le h^2(b_*-b_0)-
 \frac{(d_*-2h(b_*-b_0))_+^2}{4b_*-4-d_*}.
$$
The denominator is checked positive where used.

For each possible edge discount $w$ the three inequalities $wF_{\max}\le P_*$, $wd_*\le P_*-\Phi(d_*)$, and $w\le-\Phi'(d_*)$ ensure $P_*-wF$ is nonnegative and majorizes the concave function $\Phi$ for $F\ge d_*$. When the discount is zero only the original uniform bound is required. Averaging the individual inequalities with weights $D_{kl}/F$ is essential. It gives the sum of the discounts over the hinge, including each edge exactly once. Regrouping then uses $\sum_{i<j\in I}(g_i g_j z)_+\ge L(m,d)/2$. The checker uses zero discount when its lower bound for $L/m$ is nonpositive. Finally $\sum D_{kl}(\lambda_k+\lambda_l)=4(1-(n+1)t)$ fixes the total weight, and the worse of the two endpoints handles either sign of the edge contribution.

In dimension seven the hinge factor instead uses the argument in [weighted.md](../a05/weighted.md). For $0<M(q,b)<1$ its key identity is
$$
 M(q)-M(q,b)=(b-b_0)\frac{K(1-z_0)-M(q,b)}{q-b_0}.
$$
When $M(q)<1$ the bound at $q_1$ implies this is at least $7(b-b_0)(1-M(q,b))$. When $M(q,b)=0$, use the chord from $a$ to $q_1$ and $b\le U(U(q))$. When $M(q)\ge1$ the result follows from $M(q,b)\le M(q)$ and $0\le h\le1$. The inverse-entry subtraction is then valid with the fixed coefficient $5.82(1-y/2)$ per upper endpoint $y$, and the negative trace coefficient is tested before use.
