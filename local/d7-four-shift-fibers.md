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
