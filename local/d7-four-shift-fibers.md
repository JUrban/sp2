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

The same upper bound holds if every fiber shift is within coordinate sup norm $1/14$, modulo $D_7$, of one of the four classes $0,w,h,-w$. The shifts need not share the same perturbation within a class. A common shift of all four neighborhoods is also allowed.

Group the points by the parity of the nearby dual-lattice class as before. Inside one group, offsets near the same class differ modulo $D_7$ by an ordinary vector of sup norm at most $1/7$. The corresponding squared torus distance is at most $1/7$, so its squared reference length is at least $13/7$. Offsets near opposite classes differ by $h+r$ modulo $D_7$ with $m=\|r\|_\infty\le1/7$. Its squared torus distance by rounding is $1-2m+|r|^2\le1-m$, and its squared reference length lies between $1+m$ and $1+2m\le9/7$.

For a triple near only one class the reference squares are all at least $13/7$ and at most two, and its reference area exceeds $1/2$. For a triple using both classes, let $m,n$ be the sup norms of the residuals on the two opposite-class edges. Orient those differences from the vertex whose class occurs only once, so the remaining squared torus distance $C$ is at most $7(m+n)^2$ and at most $1/7$. The remaining reference square is $c=2-C$. Starting from $(1,1,c)$ and increasing the first two reference squares to their actual values increases the Heron polynomial by at least $2(m+n)$: both partial derivatives are at least two on the rectangle with first two squares in $[1,9/7]$ and $c\ge13/7$. Hence

$$16K^2\ge 4-C^2+2(m+n)\ge4,$$

using $C^2\le49(m+n)^4\le(8/7)(m+n)$ for $m+n\le2/7$. Thus both parity classes still have the separate planar density bound one. Their sum and the fiber density give the sharp full bound.

There are sharp packings in this neighborhood with shifts genuinely outside the four original classes. Use two square grids $\mathbb Z^2$ and $(1/2,1/2)+\mathbb Z^2$. On the first use a checkerboard of shifts $0,h$ and on the second a checkerboard of shifts $w+r,w+h+r$, where $\|r\|_\infty\le1/50$. Within each grid the original same-parity constraints hold. Across the grids the squared planar distance is at least $1/2$, and the squared torus distances of both possible difference classes, modulo sign, are at least $7(1/2-1/50)^2>3/2$. Thus these are packings of the same center density one.
