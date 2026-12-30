# Local lattice tests and a short divergence argument

08:20 UTC. The midpoint identity, imposed on two-step paths in the
graph through length $R$, forces its connected components to be
lattices. To handle approximate identities it will help to have a
general local statement. Suppose a neighborhood at every site agrees
to sufficiently small error with some packing lattice, allowed to
vary with the site. No orientation, metric, covolume, rank or common
labeling is to be prescribed.

1. For a packing lattice in dimension $n$, the volume of its Voronoi
   cell truncated at $\sqrt n$ is at least the minimum lattice covolume.
   Pad missing dimensions with independent steps of length two.
   Contract perpendicular to the span of the minimum vectors until the
   minimum vectors span. The volume never increases. Indeed for any
   finite list of sites the volume of the union of balls of the same
   radius is monotone under axis contractions, by slicing parallel
   to the axis and shrinking intervals' center distances. Pass to the
   volume per site on large boxes of labels. The final covering radius
   is at most $\sqrt n$ by rounding in a basis of independent minimum
   vectors using perpendiculars. Equality in dimension sixteen should
   force Barnes–Wall by the companion lattice theorem and the covering
   radius strictly below four at the minimizer.
2. Away from the best lattice this is a strict local estimate. Near
   Barnes–Wall seek a sharp estimate up to the divergence of a local
   antisymmetric transfer which **vanishes at every affine image**
   of a model lattice. This will allow a cutoff, since the transfer
   costs nothing at exact lattice patches in the intermediate region.
3. For small displacements $u$, the linear part $D_x$ of Voronoi
   volume minus the uniform contact stretch term vanishes on affine
   displacement fields. On the lattice it vanishes on degree two as
   well by central symmetry. Hence in lattice shifts $D$ is a sum
   of third differences, thus a divergence of linear forms on second
   differences. Every second difference is independent of the affine
   part. Use the local model rotation for those linear forms. It need
   only be accurate to first order, since it is multiplied by second
   differences. Bound quadratic errors by neighboring squared contact
   stretches using the rigidity of the contact framework. Redistribute
   a small part of the linear stretch term locally to pay those errors.
   At exact affine deformations this latter transfer between neighboring
   sites also vanishes.

If this works, it proves a sharp upper bound in a locally varying
lattice class, even before using the midpoint test. Seek a general
version independent of the dimension-specific rigidity argument.
