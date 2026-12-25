# Sharp nine-dimensional bound for four D7 shifts

Normalize center separation to $\sqrt2$. Take complete parallel $D_7$ fibers over a planar projected configuration, with all fiber shifts in one coset of $D_7^*/D_7$. This family has upper center density at most one, and that bound is attained. After multiplying by the volume of a radius-$1/\sqrt2$ ball in nine dimensions this equals the density of the laminated lattice $\Lambda_9$.

The projected points and shifts do not need to be periodic. The proof applies the planar counting bound independently to each parity class of the labels.

## Upper bound

Translate the fibers together so that the offsets belong to $D_7^*/D_7$. Write $w=(1/2,\ldots,1/2)$ and $h=(1,0,\ldots,0)$. The group of four cosets is cyclic, with $2w=h\pmod {D_7}$. The torus distances squared from zero are zero for the zero class, one for the class of $h$, and $7/4$ for the two half-integer classes. Label shifts by $0,1,2,3$ using the generator $w$. Thus pairs with the same label have squared projected distance at least two, pairs with opposite labels at least one, and pairs with adjacent labels at least $1/4$. Every projected point carries just one fiber, since the covering radius squared of $D_7$ is $7/4<2$.

Consider only the even labels $\{0,2\}$. A reference triangle whose labels all agree has squared sides $(2,2,2)$. Every other such triangle has squared sides $(1,1,2)$. Their areas are at least $1/2$, so [planar Delaunay summation and rectangular periodization](../geometry/planar-extension.md) give upper planar density one with a uniform rectangle bound for the even labels. The same applies to the odd labels $\{1,3\}$. Adding their rectangle bounds gives upper planar density two for all projected points. The covolume of $D_7$ is two, so uniform fiber counting gives upper number density one in the whole packing.

## Sharpness

Take the planar rectangular lattice $\frac12\mathbb Z\times\mathbb Z$ and assign $(m/2,n)$ the label $m+2n\pmod 4$. For a label difference of zero, the smallest nonzero squared planar lengths are at least two. To see this, $m$ is even, and if $m=0$ the condition requires $n$ even, while for $m=\pm2$ it requires $n$ odd. Values $|m|\ge4$ already give a length at least two. For label difference two, the smallest nonzero squared planar lengths are at least one since $m$ is even. For an odd label difference, $m$ is odd, giving squared planar separation at least $1/4$. This verifies every separation constraint. The construction is a lattice by additivity of the labels, and its covolume is the product of the planar area $1/2$ and the fiber covolume two.

## Why a fixed bound on every reference triangle cannot prove this result directly

In the original four-label problem, a triple with two identical outer labels and the third adjacent to them has allowed squared side minima $(1/4,1/4,2)$. These squares do not form a reference triangle. More generally, if all auxiliary lengths are at most the allowed minima for these three edges, the two sides incident to the third label have lengths at most $1/2$. Such a reference triangle has area at most $1/8$, less than the required $1/4$. The partition into the two parity classes avoids this local obstruction.

## Continuous neighborhoods of the four shifts

The same upper bound holds if every fiber shift is within coordinate sup norm $1/8$, modulo $D_7$, of one of the four classes $0,w,h,-w$. The shifts need not share the same perturbation within a class. More generally, the two pairs of neighborhoods can have independent offsets: one can use centers $a,a+h$ for the first pair and $b,b+h$ for the second with arbitrary torus classes $a,b$. Each projected point only needs to belong to one of the pairs, since no mixed-pair reference triangle enters the proof.

Group the points by the parity of the nearby dual-lattice class as before. Inside one group, offsets near the same class differ modulo $D_7$ by an ordinary vector of sup norm at most $1/4$. The corresponding squared torus distance is at most $7/16$, so its squared reference length is at least $25/16$. Offsets near opposite classes differ by $h+r$ modulo $D_7$ with $m=\|r\|_\infty\le1/4$. By rounding, the squared reference length lies between $1+2m-7m^2$ and $1+2m-m^2\le23/16$.

A triple near only one class has reference squares all in $[25/16,2]$, so it has reference area greater than $1/2$. For a triple using both classes, let $m,n$ be the sup norms of the residuals on the two opposite-class edges. Orient those differences from the vertex whose class occurs only once, so the remaining squared torus distance $C$ satisfies

$$C\le 7\min\{m+n,1/4\}^2.$$

Write $p=m(2-7m)$ and $q=n(2-7n)$. The Heron polynomial in the reference squares is bounded from below by its value at $(1+p,1+q,2-C)$ because it is nondecreasing on the relevant box. Subtracting four, this lower bound equals

$$2(2-C)(p+q)-(p-q)^2-C^2.$$

It decreases with $C$. At fixed $m+n$, the sum $p+q$ is minimized and the square $(p-q)^2$ is maximized when $|m-n|$ is largest, since $p-q=(m-n)(2-7(m+n))$. Thus it is enough to check those extreme pairs. For $m+n\le1/4$ take $n=0$ and $C=7m^2$. The lower bound on the difference simplifies to $4p-(p+C)^2=8m(1-4m)\ge0$. For $m+n\ge1/4$ take $m=1/4$ and $C=7/16$. The first and third squares are then fixed at $17/16$ and $25/16$, and increasing the second from one only increases the Heron polynomial. The case $n=0$ at the boundary gave equality. Thus both parity classes still have the separate planar density bound one, giving the sharp full bound by addition.

The radius $1/8$ is optimal for this uniform reference-triangle comparison inside each parity. For a slightly larger common neighborhood radius $s$, take shifts $s\mathbf1,-s\mathbf1,h-s\mathbf1$ in the same parity group. With $m=2s>1/4$ the two opposite-class residual norms are $m,0$ and the remaining squared torus distance is $C=7m^2$. All rounding formulas and the reference triangle remain valid for $s$ sufficiently close to $1/8$. The exact Heron difference from four is then $8m(1-4m)<0$. This constrains the triangle method and does not give a packing denser than the sharp target.

There are sharp packings in this neighborhood with shifts genuinely outside the four original classes. Use two square grids $\mathbb Z^2$ and $(1/2,1/2)+\mathbb Z^2$. On the first use a checkerboard of shifts $0,h$ and on the second a checkerboard of shifts $w+r,w+h+r$, where $\|r\|_\infty\le1/50$. Within each grid the original same-parity constraints hold. Across the grids the squared planar distance is at least $1/2$, and the squared torus distances of both possible difference classes, modulo sign, are at least $7(1/2-1/50)^2>3/2$. Thus these are packings of the same center density one.
