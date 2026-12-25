# Sharp planar-base bounds with independently rotated fibers

Normalize centre separation to $\sqrt2$. Let a packing in $\mathbb R^2\times\mathbb R^j$ consist of a set of planar points, each carrying a complete $j$-dimensional packing in its orthogonal fiber. **All orientations within the fibers, translations, and allowed stacking sequences may be chosen separately at each planar point.** The following upper bounds are sharp.

| $j$ | Admissible individual fibers | Maximum number of centres per unit $(j+2)$-volume | An attaining packing |
|---:|---|---:|---|
|3|Any Barlow packing|$1/2$|$D_5$|
|4|Any isometric copy of $D_4$|$1/\sqrt3$|$E_6$|
|5|Any isometric copy of $D_5$|$1/\sqrt2$|$E_7$|

Compare the [common-layer Barlow theorem](../local/barlow-fibered-packings.md), which gives additional estimates under alignment. The result here allows even a different stacking axis at every base point.

For two internal point sets $X,Y$ write $d(X,Y)=\inf\{|x-y|:x\in X, y\in Y\}$. Planar squared separations are at least $2-d(X,Y)^2$. All allowed fibers have number density $1/2$ with a uniform boundary error $O(L^{j-1})$ in any cube of side $L\ge1$. Indeed the lattice cases have bounded fundamental tiles. A Barlow packing has a tile for each site formed from a planar fundamental parallelogram of area $\sqrt3$ and an interval of length $2/\sqrt3$ spanning its layer's slab. Each tile has uniformly bounded diameter, regardless of rotation or stacking. By the [planar Delaunay argument](planar-extension.md) it suffices to assign each edge a positive squared reference length no larger than the actual one, such that in every triple the reference area is at least $1/2,\sqrt3/4,\sqrt2/4$, respectively. Rectangular periodization repeats the internal configurations unchanged and leaves a guard strip of width $\sqrt2$. In each case the assigned reference squares are at most two.

## Barlow fibers

First recall the geometry of the holes. Between two successive triangular layers of side $\sqrt2$ at spacing $h=2/\sqrt3$, the space is tiled by regular tetrahedra and regular octahedra of side $\sqrt2$. There is one octahedral centre per planar fundamental parallelogram per slab. To see the tiling directly, write the two layers as the classes $0,b$ of the planar triangular lattice, with $-b$ the unused hole class. Every upper site caps a lower triangular face to give a tetrahedron, and conversely. Every unused hole gives an octahedron from the three nearest sites of each layer. Their horizontal triples are negatives of each other about the hole and have squared radius $2/3$. With the vertical coordinates $\pm h/2$ they give three orthogonal antipodal pairs of unit vectors. Each of these cells is a Delaunay cell, since the nearest sites at the circumcentre are exactly its vertices. For the tetrahedra the circumcentre heights are $h/4$ and $3h/4$ and the squared radius is $3/4$. For the octahedra the height is $h/2$ and squared radius one. Other layers are farther away. Empty circumspheres imply disjoint interiors by the lower convex hull construction. Per parallelogram the two tetrahedra and one octahedron have volumes $1/3,1/3,4/3$, summing to the whole prism volume two. This proves coverage; the periodic collection within each slab is closed.

A point inside a tetrahedron is within squared distance $3/4$ of some vertex, by averaging squared distances with the point's barycentric weights. In an octahedron, use coordinates centred at its centre with vertices $\pm e_i$. For a point $r$ in it put $z=\|r\|_\infty$. The squared distance to its nearest vertex is $1-2z+|r|^2$. If this exceeds $3/4$ then $z<1/6$, since $|r|^2\le3z^2$ for $z\le1/2$, and $|r|^2\le z\|r\|_1\le z$ for $z\ge1/2$. In particular the entire space is covered at radius one.

Call a pair deep when $d(X,Y)^2>3/4$. For each such pair define $m_{XY}\in[0,1/6)$ uniquely by
$$
 1-2m_{XY}+3m_{XY}^2=d(X,Y)^2.
$$
Every point of $Y$ must be within $\sqrt3\,m_{XY}$ of an octahedral centre of $X$, by the preceding calculation and monotonicity on $[0,1/6]$. The assignment is injective because twice this distance is less than $\sqrt2$.

Now suppose both $X,Y$ and $X,Z$ are deep. The two injections into the octahedral centres of $X$ have intersecting images. Indeed each image has number density $1/2$ by the bounded displacement, whereas the target itself has density $1/2$ by the one-hole-per-slab count. If the images were disjoint their union would have density one. Thus, writing $m=m_{XY}, n=m_{XZ}$,
$$
 D=d(Y,Z)^2\le 3(m+n)^2\le1/3 .
$$
No common orientation is used in this step.

Use the actual reference squares $2-d^2$, which lie in $[1,2]$. On this cube Heron's polynomial $H(a,b,c)=2(ab+bc+ca)-a^2-b^2-c^2$ is coordinatewise nondecreasing. With at most one deep pair the reference triple dominates $(1,5/4,5/4)$ after permutation, so $H\ge4$. For two deep pairs it is $(1+2m-3m^2,1+2n-3n^2,2-D)$. Raising the first two entries from one gains at least $3(m+n)$ in $H$, as both partial derivatives are at least two on this rectangle and $2m-3m^2\ge3m/2$. Hence
$$
 H\ge4-D^2+3(m+n)\ge4,
$$
using $9(m+n)^4\le(m+n)/3$. This proves the first area bound.

## Rotated root lattices

For $D_4$ the covering radius one gives every planar distance at least one, independent of relative orientation. Use equilateral unit reference triangles.

For $D_5$ assign $\min(2-d^2,3/2)$, in $[3/4,3/2]$. If all three underlying translation lattices coincide, the [lattice extension theorem's triangle proof](planar-extension.md) gives $H\ge2$ for these clipped squares. Otherwise at least two pairs have different underlying lattices. We claim such a pair satisfies $d^2\le17/16$.

In coordinates of the first lattice suppose the second translation lattice lies in $\mathbb Z^5$. Its generating roots have squared length two, so each is integral with even sum. The second lattice is therefore contained in $D_5$, and equality follows from the equal covolumes. Otherwise there is a vector with a nonintegral coordinate. Translating a point of the second fiber by its integer multiples makes that coordinate approach within $1/4$ of an integer, measured relative to the first fiber's origin. Indeed the closure modulo one is either the whole circle or a translated regular set of at least two points.

Take a limit of the coordinatewise rounding residuals, writing $z\le1/2$ for their maximum absolute value. One coordinate is at most $1/4$ in absolute value. Rounding with a possible parity correction gives
$$
 d^2\le 1-2z+4z^2+1/16\le17/16.
$$
The final inequality follows by convexity on $[0,1/2]$. Thus the reference triple dominates $(3/4,15/16,15/16)$ whenever the lattices differ. The polynomial $H$ is coordinatewise nondecreasing on $[3/4,3/2]^3$, and $H(3/4,15/16,15/16)=9/4>2$. This gives the last bound, with strict area slack on any mixed triangle.

The constructions in [the extension theorem](planar-extension.md) attain all three values, since the face-centred cubic packing is a Barlow stacking. All conclusions about optimality here are restricted to the indicated fiber families.

## Vacancies are allowed

The same sharp upper bounds hold if **each fiber is an arbitrary subset** of its own allowed complete template, subject to the following lower bounds on retained fractions. All fractions are strict.

| Dimension | Template | Retain more than |
|---:|---|---:|
|5|Barlow|$9/10$|
|6|$D_4$|$8/9$|
|7|$D_5$|$37/38$|

More precisely, for each occupied base point the liminf of the fraction retained in centred cubes in the common internal coordinates exceeds the entry in the table. No uniformity over base points is needed. The completed templates need not constitute a packing together. Counts are bounded above using the full templates, and we show that the same planar area bounds still follow from separation of the retained points.

Here are two elementary counting facts for points separated by $\sqrt2$ inside a ball of radius $r$. If $r<1$, their mutual dot products relative to the centre are negative, so there are at most $j+1$ by affine independence in dimension $j$. For $r\ge1$ with $r^2<2$ their directions have cosines at most $s=1-1/r^2$ by the cosine rule and monotonicity in the two radii. A point at the centre precludes any other point. For unit directions $u_i$ and $N$ points,
$$
 (1/j-s)N^2\le\sum_{i,k}(1+u_i\cdot u_k)(u_i\cdot u_k-s)\le2(1-s)N .
$$
Indeed the quadratic sum of the inner products is at least $N^2/j$ by the trace inequality for the Gram matrix, their linear sum is nonnegative, and off-diagonal terms of the displayed polynomial are nonpositive. This gives at most $2j$ for $r=1$, and at most 18 for $j=5$, $r^2=10/9$.

In the following density counts take the template density $1/2$ as the unit. Assignments of bounded displacement may be counted in the same cubes, since the template boundary errors are negligible. Write $X,Y,Z$ for retained sets, with superscript $*$ for full templates.

* **Dimension five.** We still have $d(X,Y)\le1$. Otherwise every retained point of $Y$ lies within one of a missing point of $X^*$, and each missing point can account for at most six such neighbors. This gives upper fraction at most $6/10$, impossible. If $d=d(X,Y)>\sqrt{3/4}$, discard temporarily from $Y$ any point within distance strictly less than $d$ of a missing site of $X^*$. Each such site affects at most four points by the strict dot-product argument, which holds also for the open unit ball. The fraction remaining exceeds $9/10-4/10=1/2$. Every such point is at distance at least $d$ from all of $X^*$, so the injection into its octahedral centres works with exactly the same $m_{XY}$. For two deep pairs the two images each have lower fraction above $1/2$ and therefore intersect. This gives the same Heron inequalities for the retained sets.
* **Dimension six.** If $d(X,Y)>1$, every retained point of $Y$ must be within one of a missing site of $X^*$. At most eight are accounted for per missing site, contradicting the fraction above $8/9$. The unit equilateral comparison still works.
* **Dimension seven.** For identical translation lattices the actual minimum distance between the two templates is realized between retained sites. A fixed shortest shift defines a bijection of bounded displacement, and the two retained fractions sum to more than one. For different lattices, in coordinates of $X^*$ choose a vector $v$ of the lattice of $Y^*$ having one coordinate at distance at least $1/3$ from the integers. This is possible by taking multiples of a vector with a nonintegral coordinate, using the circle subgroup description above. Of $y,y+v$ at least one has that coordinate within $1/3$ of an integer relative to the origin of $X^*$, since the complementary open arc has length $1/3$. Consequently good points with such a coordinate have lower fraction at least $1/2$ in $Y^*$ by translating the count by $v$. The rounding estimate gives squared distance to $X^*$ at most $1-2z+4z^2+1/9\le10/9$. After deletions in $Y^*$ the good points have lower fraction greater than $1/2-1/38=18/38$. Missing points in $X^*$ can account for strictly less than this fraction at 18 per missing point. Thus $d(X,Y)^2\le10/9$. A mixed triple now dominates $(3/4,8/9,8/9)$ after the same clipping, still giving $H>2$.

In particular the hypotheses permit independent vacancies even in nonperiodic packings. They require a positive lower occupancy in each fiber. They do not address a general packing with isolated points in the fibers.
