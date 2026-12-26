# Pair-dependent local grids with shift errors

We prove the [perturbed local condition](README.md). Work with any
finite family and join the **relevant** pairs, i.e. those in triples
contained in open disks of radius $R=1/\sqrt2$. All center differences
within the two layers of a graph edge are within $2\delta$ of a
half-grid through zero, in a frame allowed to depend on this edge.

## Discrete local lifts

Write the translation lattices as $U_iD_7$. On a graph edge both
translation lattices lie exactly on its grid through zero.
Indeed the multiples of every translation are within $2\delta$ of
the grid. Any nonzero residue in one coordinate modulo half-steps
has a multiple of distance at least $1/8$ from zero. Thus when
$2\delta<1/8$ each residue vanishes. In the edge's grid frame the
two matrices $U_i,U_j$ have half-integral entries as in the
[rotation proof](../../lead/layers/rotation.md). Consequently
$U_i^\top U_j$ has quarter-integer entries. The displacement
of two chosen origins $x_i,x_j$ is within $2\delta$ of an exact
edge-grid vector $v_{ij}$ which is a quarter vector in **both**
layer frames. For $4\delta<1/4$ this is the unique nearest
quarter vector in the first frame and is independent of the
choice of compatible grid. Use $v_{ji}=-v_{ij}$.

On a graph neighborhood of fixed radius $L=10$, take the root
origin as zero and add the $v_{ij}$ along paths of length at most
$L$ to obtain rounded origins. The error at each site after a common
translation is at most $2L\delta$. All orientations in the root
frame have entries in $4^{-L}\mathbb Z$, since they are products
of at most $L$ quarter matrices. Every rounded edge vector between
sites of the neighborhood belongs in the root frame to
$4^{-(L+1)}\mathbb Z^7$. On any such edge the discrepancy between
the difference of the rounded origins and its $v_{ij}$ has norm
at most $(4L+2)\delta$. Choose this strictly below $4^{-(L+1)}$.
Then all differences agree exactly on the graph edges, including
ones not on the chosen paths. Rounded origins on a connected
subgraph agree up to translation across neighborhoods.

There are only finitely many relative frames and rounded origins
modulo the translation lattices in these neighborhoods. For example
choose the original $x_i$ in fixed bounded fundamental tiles. Apply
the [metric completion](README.md) to all rounded cube classes in
each neighborhood. Every graph edge connects compatible classes,
so $K$, equality and relative parity on an edge are intrinsic
and agree across neighborhoods. Choices on incompatible pairs
need only be made locally. The only decisions in the assignment
concern graph edges. Use the same selection and sector rules as in
[the angular audit](../binary/ledger.md), with cuts only on graph
edges and negative triples tested only on graph triangles.

## Separation estimates within a neighborhood

The absolute planar separation is at least $1/2$ by the rounding
bound in [the fixed-grid local proof](../../lead/layers/full.md).
For compatible rounded classes, including equal classes, all required
pair inequalities hold up to $O(\delta)$ by translation of the
rounded layers. The single-class bounds in [the ledger](../binary/ledger.md)
hold in the common frame of that class. For incompatible classes,
the assigned distance is three or four, so any squared planar gap
at least $T=5/4$ suffices. Here are the details ensuring all other
uses of pair inequalities are valid.

1. For neighbors $s,t$ of a center $p$ with both incident squares
   at most $C=1.44$, every needed comparison holds. If the mutual
   square is below $T$, the three sites are in an open $R$-disk,
   because a triangle of largest side at most $1.2$ has enclosing
   radius at most $1.2/\sqrt3<R$. For an acute triangle use its
   largest angle of at least $\pi/3$, and for other triangles use
   the longest side as diameter. Thus all three pairs are graph
   edges. In particular compact feet are active, since for the
   foot of $ps$ the only concern is a shorter direction $pt$,
   necessarily also compact. Bearings of longer directions are
   still distinct and uniformly separated by the unconditional
   gap $1/2$ and $\sqrt2-1<1/2$.
2. At every interior corner the sites are all in a common open
   $R$-disk. The same holds for a fourth competitor in its closed
   circumdisk. Thus mixed triangles, transfers, and single-class
   corners use compatible pairs throughout. A gap going through
   the circle needs only its incident charges and circle
   half-angles, so no additional distance bound on the pair of
   neighbors is required. In particular two long directions have
   uniformly positive gap even using only separation $1/2$.
3. Negative blocks involve endpoints and compact bearings with
   squared distances to the center at most $C$. All comparisons
   therefore follow from item 1. Any block passing the angular
   overlap test is itself based on a graph triangle, by taking a
   point of overlap on the radius-$D$ circle, $D=3/5<R$.
4. A hypothetical triple of retained sites at $z$ off boundaries
   consists of three pairwise joined sites. For first-kind
   companions the original three compatible classes supply all
   pair bounds, since each companion has the class of its
   supported site. For a second-kind support at $p$ the two
   companions $s,t$ are the ends of the short side of a critical
   triangle, with the same class. At least one of them lies
   **strictly** within $R$ of $z$. To verify this, work first
   in a limit of the critical boxes. The cosine at $p$ is at
   least $1-1.02/(2T)>.59$ by monotonicity on the acute box.
   The ray toward $z$ lies inside the wedge, so one companion
   has projection on the ray at least
   $\sqrt{T(1+.59)/2}>.99$. Since $D\le|p-z|\le.633$, its
   squared distance to $z$ is at most
   $1.28+D^2-2D(.99)<1/2$. This persists for small errors.
   Thus the entire fourth class is compatible with every original
   class by that one's graph edges. In particular both companions
   enjoy all the required comparisons.

These are precisely the comparisons needed by the
[parity-free metric tests](metric.md). In items 1 and 3 if a pair
is compatible, its rounded gap follows from compatibility whether
or not it is a graph edge. If it is incompatible the only cases
left have actual gap square at least $T$. It is immaterial that
the chosen weak distance on such pairs might differ across local
neighborhoods. All discrete decisions, actual areas and charges are
intrinsic on the graph. The compactness and strictness arguments
therefore give the multiplicity bound and (1) of
[the local rotation proof](../../lead/layers/full.md), with the
same limiting sectors. Each critical group has signed area excess
bounded below by $-O(\delta)$.

## Companion and perturbation

We detail the only extra issue at a limiting mixed triangle
$A,B,C$ in [the six-point notation](../../lead/layers/pair.md).
The [forcing argument](../../lead/layers/full.md) produces a
fourth covering site $q$ near $O=(0,3/8)$ in the limit. In the actual
sequence the original three vertices and this site are mutually
joined. Its sector-defining neighbors are in the same graph
neighborhood. For the [contact calculation](../binary/contacts.md)
the relation
$$
 H(q,A)+H(q,C)\ge5/4
$$
follows from $K(A,C)=3$ and the perimeter bound, treating equality
of classes separately. Thus its first calculation forces $q$ to
have the opposite class of $A$ and the stated position bounds.
A square sector is excluded by the weighted mean argument in
[the independent perturbation proof](../binary/README.md), since
this class has distance four to $C$.

So $q$ is in a second limiting critical triangle, with other class
$W$ at distance three from $q$. That class has distance four to
$A$, and these two classes are compatible, because $q$ is opposite
to $A$ and the second triangle uses compatible pairs. It follows
that vertices of class $W$ have squared distances at least one
to $A,B$. The geometric segment argument of the contact lemma
gives a vertex $r$ at squared distance below $3/4$ from $C$,
necessarily of class $W$. We **do not yet infer** that $W$ is
opposite to $C$. At this step only the universal lower square
$1/4$ to $C$ is needed. The vertex is indeed distinct from $C$,
since the two classes of the second triangle are at distances
seven and four from $A$, while $C$ is at distance three.

The remaining calculation of the contact lemma now applies
literally to the positions. It uses $|q-r|^2=5/4$, the two lower
squares one to $A,B$, and
$1/4\le |r-C|^2<3/4$. Thus $q=(0,0)$ and $r=(\pm1/2,1)$.
The third vertex is the other sign by the final two-circle
calculation there. In the limiting configuration $q,C$ and both
new base vertices all lie strictly inside the open $R$-disk about
$(0,5/8)$. So those edges are present in every sufficiently late
configuration of the sequence. In particular $C,W$ are compatible
and their gap $1/2$ forces $K(C,W)=7$. This proves the required
opposite relation without any parity condition on triangles.

All six rounded layers now fit a single grid. Indeed the rounded
classes of $A$ and $C$ are compatible, the other classes are their
opposites, and the two parities of each base share a cube class.
The two-frame velocity estimate of [the local rotation proof](../../lead/layers/full.md)
therefore applies to all candidate matches. Matching is intrinsic,
since both joined four-site subsets are connected together and
the rounded edge displacements agree on them. The identical
bounded-incidence and defect-measure argument proves the finite
inequality for every finite family, hence the sharp density bound.
No joint grid for the full graph has been assumed.
