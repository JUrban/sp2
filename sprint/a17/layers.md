# Sharp layer bounds from 14 through 23 dimensions

Use minimum center separation $\sqrt2$. Number density counts centers per unit volume. Center density is the number density divided by $2^{n/2}$. These results concern specified families of packings.

A packing with layers of dimension $d$ lies in $\mathbb R^{n-d}\times\mathbb R^d$, with one full layer in the second factor above each occupied point of the first factor. The projected set is arbitrary. No periodicity or common frame is required. Internal orthogonal transformations, translations and all choices allowed in the definition of a layer can vary freely from one point to another, subject to the separation constraint.

Use the following possible shapes, always requiring the layer itself to be a packing.

* $B_{12}$ consists of $E_8$ layers over $D_4/\sqrt2$.
* $B_{15}$ is any union of 16 disjoint isometric copies of $D_{15}$.
* $B_{16}$ is any union of 32 disjoint isometric copies of $D_{16}$. One may also allow $E_8$ layers over $E_8/\sqrt2$ in place of any such union.
* $B_{20}$ consists of $B_{16}$ layers over $D_4/2$.

**Theorem.** The maximum upper densities for these classes are as follows. In dimension 20 the arbitrary-base result uses Theorem 1.1 of [Jaswal's 4D paper](../../papers/jaswal-dim4.txt) as an external input. The other rows are independent of this input.

| $n$ | Allowed layers | Sharp number density | Sharp center density |
|---:|:---|---:|---:|
|14|$B_{12}$|$8/\sqrt3$|$1/(16\sqrt3)$|
|15|$B_{12}$|$8$|$2^{-9/2}$|
|16|$B_{15}$, or full $E_8$ over an arbitrary 8D base|$16$|$1/16$|
|17|$B_{16}$|$16\sqrt2$|$1/16$|
|18|$B_{16}$|$64/\sqrt3$|$1/(8\sqrt3)$|
|19|$B_{16}$|$64$|$2^{-7/2}$|
|20|$B_{16}$|$128$|$1/8$|
|21|$B_{20}$|$256$|$2^{-5/2}$|
|22|$B_{20}$|$1024/\sqrt3$|$1/(2\sqrt3)$|
|23|$B_{20}$|$1024\sqrt2$|$1/2$|

The values coincide with the [workspace lattice lower benchmarks](../../external/alexlegeartis_SpherePackings/LATTICE_LOWER_BOUNDS_1_48.md). In dimensions **15–17** they also match the [unrestricted lower benchmarks](../../external/alexlegeartis_SpherePackings/LOWER_BOUNDS_1_96.md). The latter table contains strictly better densities in 14 and 18–23. No unrestricted optimum is asserted. For example, in 17D even completely independent orientations of the 32 constituent checkerboards at each height cannot beat center density $1/16$.

## Upper bounds

Below are the layer number densities $N$ and upper bounds on squared covering radii $R^2$.
 
| Shape | $N$ | $R^2$ at most |
|---|---:|---:|
| $E_8$ | 1 | 1 |
| $B_{12}$ | 2 | $3/2$ |
| $B_{15}$ | 8 | $7/4$ |
| $B_{16}$ | 16 | $3/2$ |
| $B_{20}$ | 128 | $7/4$ |

The two checkerboard union rows use the [covering theorem](covering.md). For the others the estimates follow by summing squared covering radii and multiplying densities, choosing a nearest projected point first. For completeness $D_4$ has covolume two and squared covering radius at most one by the parity rounding bound $4m^2+1-2m\le1$ for largest rounding residual $0\le m\le1/2$. Write $E=E_8=D_8\cup(h+D_8)$ with $h$ the all-halves vector. Its covolume is one, its minimum squared length is two and its squared covering radius is at most one. Indeed if the absolute rounding residuals $a_i$ sum to at most two, parity correction gives squared distance to $D_8$ at most $1-2m+\sum a_i^2\le1$. Otherwise the same argument applies after subtracting $h$, since the residuals become $1/2-a_i$.

Two different projected points must have distance at least $s=\sqrt{2-R^2}$, by taking a site in the second layer and finding a nearby site of the first. In base dimensions $q=1,2,3,4,8$, the sharp number densities at separation $s$ are respectively
$$
 s^{-1},\quad 2s^{-2}/\sqrt3,\quad \sqrt2\,s^{-3},\quad 2s^{-4},\quad 16s^{-8}
$$
by the line bound, planar hexagonal theorem, Kepler theorem, stated 4D input and Viazovska's theorem. Multiplication by $N$ yields the claimed upper bounds. In 20D the same value follows from the classical lattice theorem in dimension four if the projected points are contained in a lattice of minimum separation $s$.

For arbitrary upper densities the multiplication works uniformly. In its own span each layer meets any cube of side $L$ in at most $NL^d+O(L^{d-1})$ sites, with a uniform constant for all rotations, offsets and internal choices. Indeed each lattice has bounded-diameter tiles of its exact covolume and in each recursive construction we can take products of a base tile with the corresponding fiber tiles. Taking a bounded number of disjoint lattice copies also gives the count by summation. The projected count in a cube follows from the sharp upper density at separation $s$ by periodically repeating the cube with a gap $s$. Thus the product bound holds on large aligned cubes and then on growing balls by tiling with fixed large cubes. For the attaining lattices below these densities are limits.

## A single construction for all the rows

We describe a gluing construction in three blocks, with a direct proof so the lower bounds do not depend on the classification of any lattice.

In $E/2E$ let $q([x])=|x|^2/2\bmod 2$. This is an eight-dimensional quadratic space over $\mathbb F_2$, with polar form $x\cdot y\bmod2$. Indeed $E$ is integral and even by its description above, and is self-dual by covolume one. In particular the polar form is nonsingular. Index the eight coordinates by $\mathbb F_2^3$. Let $A$ be the subspace generated by $[2e_1]$ and the three binary coordinate functions viewed as integer vectors of length eight. It has dimension four. Any nonzero binary linear function has weight four and thus is nonconstant modulo two, while each element of $2E$ is constant modulo two and $2e_1\notin2E$. These classes are totally singular because the four generators have squared length four and their mutual dot products are even.

Choose a complementary totally singular subspace $C$. To see existence take a basis $a_j$ of $A$ and polar duals $c_i$ with $c_i\cdot a_j=\delta_{ij}$ modulo two. For $i$ in order, add earlier $a_j$ to $c_i$ as needed to make its polar products with the earlier $c_j$ zero, and add $a_i$ as needed to make $q(c_i)=0$. This leaves the duality unchanged.

Consider the lattice of triples $(x,y,z)/2$ for $x,y,z\in E$ whose classes modulo $2E$ take the form
$$
 [x]=a_1+c,\qquad [y]=a_2+c,\qquad [z]=a_3+c,
 \qquad a_i\in A,\quad a_1+a_2+a_3=0,\quad c\in C. \tag{1}
$$
The minimum squared length is at least two. A nonzero component of zero class already contributes at least eight before dividing the vector by two. With $c=0$ and some nonzero class, at least two classes are nonzero and singular, each contributing at least four. With $c\ne0$ all three are nonzero, contributing at least six in total, and the total squared length before division is divisible by four since $\sum_i q(a_i+c)=\sum_i a_i\cdot c=0\bmod2$.

Projection onto the third block gives all of $E/2$ (here denoting the geometrically scaled lattice). Above each point the 16-dimensional layer is a translate of
$$
 W=\bigcup_{[a]\in A}(E+a/2)\times(E+a/2). \tag{2}
$$
In (2) choose any lifts $a\in E$. This is a union of 32 translates of $D_{16}$ by halves of the binary words given by the affine functions on $\mathbb F_2^4$. Indeed split the 16 coordinates into two eight-coordinate blocks. The shift from $2e_1$ extends $D_8\times D_8$ to $D_{16}$ by allowing both block sums odd. The two $E$ factors allow independent constant half-shifts on the blocks, and the three linear functions supply the same linear part on both blocks. Binary addition inside half-shifts can change the integral part by overlap vectors, which have even total sum for these affine words. Equivalently, all 32 displayed translates are contained in (2) and their combined density $16$ equals that of (2).

Projection of $W$ onto either block is isometric to $E/\sqrt2$ with full $E$ fibers. In fact the projection equals $\mathbb Z^8$ plus half of the binary affine words on $\mathbb F_2^3$. It equals the image of $E$ under the map applying
$$
 (u,v)\longmapsto ((u+v)/2,(u-v)/2) \tag{3}
$$
to the four pairs indexed by the last bit. For $D_8$ the phases are equal within each pair with an even number of half-odd pairs. This gives the affine functions of the first two bits, since the four-bit even words are exactly those functions. Adding $h$ gives the other choices by toggling the first entry in every pair. The image contains $\mathbb Z^8$ by applying the inverse map. Also (3) applied to two pairs maps $D_4$ to $D_4^*=\mathbb Z^4\cup((1/2)^4+\mathbb Z^4)$, where $(1/2)^4$ denotes a four-vector of halves.

Finally, projection of $E$ onto the last four coordinates gives $D_4^*$ with kernel $D_4$ in the first four. These facts give all the required layers.

* For **16D**, use $W$. Besides its full $E$ description it has $B_{15}$ layers over $(1/2)\mathbb Z$ by taking a single coordinate as height. Each prescribed height fixes one bit, leaving 16 words and one $D_{15}$ coset per word.
* For **14–15D**, project the second block of $W$, in its $E/\sqrt2$ coordinates, onto the last four coordinates. The base is $D_4^*/\sqrt2$, isometric to $D_4/2$ by (3), with $B_{12}$ fibers. Restrict this base to a copy of $A_2/2$ or $D_3/2$ respectively.
* For **17–20D**, take (1) with third block restricted after scaling to $A_1/2,A_2/2,D_3/2,D_4/2$ respectively, all contained in $E/2$. These are the required bases, each carrying a full translate of $W$.
* For **21–23D**, project the third block of (1) onto the last four coordinates. This gives $D_4^*/2$ with $B_{20}$ fibers. In its $D_4/(2\sqrt2)$ coordinates restrict to $A_1,A_2,D_3$ at the same scale.

Here $A_1$ and $A_2$ are the zero-sum sublattices of $\mathbb Z^2$ and $\mathbb Z^3$ inside the first coordinates, and $D_3$ uses the first three coordinates. Each restriction is viewed in its own span. The projected lattices have minimum distance and density as used in the upper bounds, completing all the attainments.
