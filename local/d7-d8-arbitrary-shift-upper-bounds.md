# Upper bounds for arbitrary planar D7 and D8 shifts

Normalize center separation to $\sqrt2$. Allow any packing invariant under a fixed $D_j$ of rank $j=7$ or $8$, projecting onto its orthogonal plane. Count projected points with multiplicity if more than one fiber lies above one point. The following bounds do not restrict the fiber shifts.

| Fixed fiber periods | Upper planar number density | Upper number density in the full space |
| --- | ---: | ---: |
| $D_7$ in nine dimensions | $8/\pi$ | $4/\pi$ |
| $D_8$ in ten dimensions | $216/(25\pi)$ | $108/(25\pi)$ |

These are upper bounds for the indicated fiber families. The sharp comparison targets for the unrestricted packing problem in these dimensions have number densities one and $5/4$, respectively, in this normalization. [Cohn's packing density table](https://cohn.mit.edu/sphere-packing/).

## Moment constraint on close projected triples

Write $d(t)$ for torus distance to zero in $\mathbb R^j/D_j$ and $S(t)$ for the sum of the coordinatewise distances to the nearest integer. As in the [D8 line argument](d8-line-fibers.md),

$$d(t)^2>1\quad\Longrightarrow\quad S(t)\ge2d(t)^2.$$

This implication follows from rounding, since with $m$ the largest rounding residual the squared distance is at most $S/2$ for even rounded sum and at most $1+m(S-2)$ otherwise. For any shift triple, the sum of the three $S$ values of its differences is at most $j$ by the circle triangle inequality. If a projected triple has all pair distances $g_{12},g_{13},g_{23}$ strictly below one, the separation condition implies

$$12-2\sum_{a<b}g_{ab}^2\le j.$$

Therefore $\sum_{a<b}g_{ab}^2\ge5/2$ for $j=7$ and at least two for $j=8$. If the points are $p_1,p_2,p_3$, their summed squared distances from any point $z$ are at least one third of the summed squared pair distances, by the centroid identity.

## Bounds by integrating disks and radial weights

For $D_7$, an open projected disk of radius $1/2$ cannot contain three points, since their summed squared distances to its center would be strictly less than $3/4$, contradicting the lower bound $5/6$. Integrate the count of projected points in such disks over the possible disk centers. Points in a given large square are counted over its radius-$1/2$ enlargement. The disk area $\pi/4$ and the pointwise upper count two give the uniform asymptotic upper planar density $8/\pi$.

For $D_8$, an open disk of radius $1/2$ contains at most three projected occurrences. Indeed, any four within it would have each of their four triples satisfy the bound two on summed squared pair distances. Summing counts each pair twice, so the sum of squared pair distances for the four points would be at least four. The four-point centroid identity would then require the summed squared distances to the disk center to be at least one, contrary to each being strictly below $1/4$.

For $D_8$ put the weight $f(r)=\min\{1,10/3-12r^2\}$ on $0\le r<1/2$, and zero elsewhere. Any test point with at most two projected occurrences in its open radius-$1/2$ disk receives total weight at most two. If there are three occurrences, then their summed squared radii are at least $2/3$ by the triple constraint. Hence their total weight is at most $3(10/3)-12(2/3)=2$ in this case as well. The integral of the weight over the plane is

$$\int_0^{1/2}2\pi r f(r)\,dr=\frac{25\pi}{108},$$

as the two branches meet at $r^2=7/36$. Integrating the pointwise bound two over large enlarged squares bounds the planar number density by $216/(25\pi)$.

In both dimensions the estimates above give uniform finite-square counts up to a boundary term. Every fiber is a translate of a lattice of covolume two and has at most $(L+O(1))^j/2$ centers in a side-$L$ aligned cube. Tiling the full space by such cubes and successively taking ball radius and cube size to infinity bounds the full number density by half the corresponding planar bound.
