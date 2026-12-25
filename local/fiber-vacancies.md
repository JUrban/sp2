# Vacancy bounds for the planar fiber arguments

Here the retained fraction in a fiber means its lower limiting number of retained sites in large centered cubes, divided by the number in its full template. The same choice of fiber-space cube axes can be used throughout. All judgments below concern arbitrary deterministic deletions.

## A common fiber translation lattice

For any of the fixed-lattice fiber theorems, the same density upper bound holds when each fiber retains strictly more than half of its original coset. In fact, for cosets $L+t,L+u$, take a shortest displacement $v$ from the first coset to the second. Translation by $v$ is a bijection of bounded displacement between the cosets. If both retained fractions exceed $1/2$, the translated retained set of the first coset intersects the retained set of the second, by counting in large cubes. Hence the minimum possible internal displacement of the complete pair is also present in the retained pair. This recovers every projected reference length in the original arguments. Full fiber counts serve as upper estimates for the retained counts.

This applies to the five-dimensional bound for fixed [D3 fibers](d3-fibered-packings.md) and [nearby lattices](d3-fiber-perturbations.md), to the fixed [D4 fibers in dimension six or seven](d4-fibered-packings.md), to the [D5 and D6 triangle results](d5-d6-fiber-triangles.md) when orientations are common, and to the [nine-dimensional D7 shift result](d7-four-shift-fibers.md).

## Independently rotated D5 fibers in dimension seven

The vacancy threshold $37/38$ in the [rotated-fiber argument](../geometry/rotated-fibers.md) can be lowered to $23/24$. Same-orientation pairs reduce to the preceding comparison. Below we write $1/2$, the number density of a complete $D_5$ fiber, as one unit of fiber density.

For different orientations, work in coordinates of the first template $D_5$. Choose a coordinate in which the projected additive subgroup of the second translation lattice modulo one is nontrivial. Such a coordinate exists because an integral rotated $D_5$ lattice has exactly the same roots and hence equals the original. If this coordinate subgroup has order two or four, at least half the sites of the second template have that coordinate within $1/4$ of the nearest integer, relative to the origin of the first template. This follows by averaging over the two or four integer translates of a generator vector. Their squared distance to the first template is at most $17/16$, by the rounding calculation with one residual bounded by $1/4$.

For every other finite order $p\ge3$, the proportion good within coordinate residual $1/3$ is at least $\lfloor2p/3\rfloor/p\ge4/7$. For $p=3,5,6,7,8$ this is direct, and for $p\ge9$ use $\lfloor2p/3\rfloor/p\ge2/3-2/(3p)$. If the subgroup is infinite, choose a vector whose coordinate step modulo one is within $1/1000$ of $1/7$. In a block of seven successive translates the complementary open arc of length $1/3$ contains at most three points, since the four-point span in any circular arc is at least $3/7-6/1000>1/3$. Thus there are at least four good sites per translated block. In both cases the lower fraction of good sites is at least $4/7$ and their squared distance to the first template is at most $10/9$ by rounding with one residual at most $1/3$. Boundary errors vanish when counting the fixed finite translates in large cubes.

We use the following small exact spherical-code certificates to bound how many good sites can be blocked by a missing site. In dimension five the kernel

$$f(t)=(t-s)(t+b)^2$$

has nonnegative coefficients in the normalized Gegenbauer polynomials $1,t,(5t^2-1)/4,(7t^3-3t)/4$ for the two choices below. The constant coefficient is $f_0=(2b-s)/5-b^2s$, and the linear coefficient in that basis is $3/7+b^2-2bs$. The other two coefficients are $4(2b-s)/5$ and $4/7$. The polynomial is nonpositive on $[-1,s]$. Hence positivity of the spherical harmonic kernels bounds the code size by $f(1)/f_0$.

| Squared radius bound for centers | Spherical cosine bound $s$ | $b$ | $f(1)/f_0$ | Integral size bound |
| --- | --- | --- | --- | --- |
| $17/16$ | $1/17$ | $9/11$ | $800/71$ | $11$ |
| $10/9$ | $1/10$ | $11/15$ | $234/19$ | $12$ |

As in the original vacancy argument, if retained sets failed the distance bound then every retained good site would be accounted for by a missing site of the first template. With vacancies below $1/24$ in each template, the first case has strictly more than $1/2-1/24=11/24$ good retained sites per density unit, but fewer than $11/24$ can be blocked. The second case has more than $4/7-1/24$ good retained sites per unit, while fewer than $12/24$ can be blocked, and $4/7-1/24>12/24$. Thus every mixed projected edge has squared length at least $2-10/9=8/9$. This gives the same strict mixed-triangle area comparison as before and proves the seven-dimensional upper bound under the improved occupancy hypothesis.
