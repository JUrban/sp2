# Equality for D7 layers on a common half-grid

Use the hypotheses and notation of [the rotated layer theorem](../../lead/layers/rotation.md). A cube class is $A=x+U\mathbb Z^7$, its opposite $A^*=x+U(\mathbf1/2+\mathbb Z^7)$, and its two parities are the two cosets of $UD_7$ in $A$. A site carries one such parity as its internal layer. Translate the common grid to $\tfrac12\mathbb Z^7$.

**Classification.** Periodic number density one is attained precisely by periodic patterns in the following two families, up to planar isometry. Distinct frames are possible in the second family.

1. **Double square grids.** The first family of [the common-frame classification](../hybrid/binary/equality.md) is unchanged. The two planar unit grids have the same orientation. Each carries one cube class in checkerboard parities. The two classes use the same internal frame, with six or seven half-odd coordinates in their relative translation in that frame. The planar translation between the grids has distance $1/\sqrt2$ or at least $1/2$ from the unit grid, respectively.
2. **Parallel rows.** On each line $y=n$ for $n\in\mathbb Z$ choose a cube class $A_n$. At the integer horizontal coordinates put $A_n$ and at the half-odd horizontal coordinates put $A_n^*$. Alternate the parities at unit steps within each of the two subrows. Use the transition rule below between every two successive rows. There are no further conditions.

All the cube classes used here must lie on the common half-grid. Every pattern as specified, even without periodicity, gives a packing with number density one. The local stability statement of the common-frame classification also holds, with exact matches of cube classes and parities and the same tolerance on planar positions.

## Transition rule

Take consecutive classes $A,B$ at integer horizontal coordinates. Use the origin and frame of $A$, so that
$$
 A=\mathbb Z^7,\qquad B=t+W\mathbb Z^7 .
$$
The following conditions are necessary and sufficient.

* Every point of $B$ has half-integral coordinates in this frame, with **zero or four** half-odd coordinates. Equivalently $t,W$ are half-integral and every binary word of $2t+\operatorname{im}(2W)$ modulo two has weight zero or four.
* At $x=0$ the two chosen parities have disjoint point sets. Require the same at $x=1/2$ for the two opposite classes.

When $A,B$ are disjoint, both parity tests are automatic. When they intersect, the two selected parities at $x=0$ must be opposite on the intersection. This fixes the phase of one subrow given the other. The same applies independently to the opposite classes at $x=1/2$. This includes the case $A=B$.

## An example with genuinely different frames

Write $H$ for a four-by-four Hadamard matrix with entries $\pm1$, and take
$$
 W=(H/2)\oplus I_3,\qquad
 t=(1,1,0,0,1,1,0)/2.
$$
Alternate the rows with integer classes $A=\mathbb Z^7$ and $B=t+W\mathbb Z^7$. All fractional words in $B$ have weight four, since the first four positions toggle together. There are no intersections and the same parity phases can be used on each return to a row type. This gives horizontal and vertical periods two. Each internal layer has periods $2\mathbb Z^7$, since twice any row of a grid-compatible frame is integral with even sum. The two internal translation lattices differ. For example $W(e_1+e_5)$ belongs to $WD_7$ and is not integral.

## Reduction to rows

The four-label principle in [the rotated theorem](../../lead/layers/rotation.md) applies also to the [vanishing slack argument](../hybrid/binary/slack.md), since the same reservations, strict inequalities and estimated block costs are used. Thus the reduction in [the common-frame classification](../hybrid/binary/equality.md) gives stars composed of square sectors and critical mixed corners with double coverage almost everywhere. Here classes replace words, $K$ replaces Hamming distance, and star and opposite refer to the involution $A\mapsto A^*$. We check the use of these replacements.

* The labels on the fixed grid range over a finite set. Every frame has entries among $0,\pm1/2,\pm1$, and $2\mathbb Z^7$ is a common period lattice. Thus the same limiting extraction works. For a periodic packing, four times any period acts trivially on the internal classes and parities, because the internal translation in the period belongs to the half-grid. The projection therefore has periodic data.
* The [complementary contact lemma](../../a53/binary/contacts.md) uses at most four classes since each of its two tiles uses at most two. Apply one four-word representation to those tiles. A complementary pair in the representation has $K=7$ and therefore consists of actual opposite classes in the same frame.
* The rest of the propagation proof uses equality of classes, uniqueness of the opposite, and $K(A^*,B)=7-K(A,B)$. These hold globally. In particular two mixed unit edges at a common vertex have midpoints of the same opposite class, forcing collinearity. The same horizontal continuation forces whole rows of alternating opposite classes, and a mixed transition gives $K(A,B)=4$ while a square transition gives $A=B$. A further site cannot be close to a complementary pair because its two $K$ distances sum to seven.
* With no mixed edge, the classification gives two planar square grids and $K\ge6$ between their classes. By the rotated theorem this forces the same frame, giving exactly the first family.

Consequently only the actual separation constraints across two rows remain to be checked. These are stronger than the abstract $K$ inequalities in some cases.

## Proof of the transition rule

Take any $y\in B$. Its parity occurs in the second row at some integer $x$. Vertically below, its internal distance from the prescribed parity in $A$ must be at least one. At offsets $\pm1/2$ the two nearest sites of the first row carry both parities of $A^*$. Thus its squared distance to **all** of $A^*$ must be at least $3/4$.

Relative to $A$, the coordinates of $y$ are quarter integers. There are zero or four odd-quarter entries since its squared norm times four is integral. With four, let $l$ count half-odd entries among the remaining three. For $l>0$ the squared distance to either parity of $A$ is $(1+l)/4$, since rounding any half tie gives parity freedom. For $l=0$ the cost is at most $1/4+1/2=3/4$ even with a parity correction. Thus the only candidate would be $l=3$, but then the squared distance to $A^*$ is $1/4$. There are no odd quarters.

If $y$ has $k>0$ half-odd entries, the vertical comparison forces $k/4\ge1$, and the offset comparisons force $(7-k)/4\ge3/4$. Hence $k=4$. An integral $y$ is possible only when the vertically prescribed parity does not contain $y$. This proves necessity, including the two disjointness tests directly from vertical separation.

Conversely, the same fractional-word condition holds for $B^*$ relative to $A^*$. Indeed the difference of the two opposite shifts lies in $\mathbb Z^7+W\mathbb Z^7$ by the dual-lattice identity in §2 of the rotated theorem. Thus in $A$ coordinates the fractional words of $B^*$ are exactly the complements of those of $B$. In particular $A,B$ intersect precisely when $A^*,B^*$ do. Both kinds of offset pairs have squared internal separation at least $3/4$.

For vertical pairs a word of weight four already gives squared separation at least one. For a common point of the two cube classes, disjointness of the chosen parities ensures the distance to the chosen opposite layer is at least one by integrality. The tests at $x=0,1/2$ suffice for all horizontal translations by integers. Indeed, on the intersection of any two cube classes their parity functions differ by a constant modulo two. For two common points $u,v$ the change of either parity is $|u-v|^2\bmod 2$ in either orthonormal integer frame. Thus at a nonempty intersection the tests specify opposite phases and remain valid when both parities switch. To see the phase is forced, note that the intersection contains both parities of each class. In the first frame $W\mathbf1$ belongs to the intersection of the translation lattices since $W$ is half-integral orthogonal with row sums integral, and its squared length is seven. The same applies to the opposite classes.

Within a row the unit step comparisons follow from alternating parity. Opposite classes have squared internal separation $7/4$ at every half-step. Every other pair has projected squared gap at least two. This proves sufficiency. Each planar pattern has density two, and each internal layer has covolume two and a uniformly bounded fundamental tile, giving number density one.

See [E8 rows and period lattices](periods.md) for examples inequivalent under arbitrary isometries to all common-frame $D_7$ layer packings, including a periodic example with **no** translation period of length $\sqrt2$.

The [transition counts](transitions.md) enumerate the compatible second rows in each half-integral relative frame when the first row uses the standard frame.
