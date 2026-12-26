# Pair-dependent grids for rotated D7 layers

Take full layers $\{p\}\times(x_p+U_pD_7)$ in nine dimensions at
minimum separation $\sqrt2$. Frames may vary. A grid is a translate of
$\tfrac12\mathbb Z^7$ in any orthonormal frame of the internal space.
The following two sufficient conditions each imply sharp upper
number density one. They permit a **different grid for each pair**.

* **Exact short-pair condition.** Whenever $|p-q|^2<5/4$, all
  internal centers of the two layers lie on some grid. The
  [improved threshold](sharp.md) even allows replacing $5/4$
  by $1.2499$ and [testing only relevant pairs](relevant.md).
* **Perturbed local condition.** There is an absolute $\delta>0$
  such that it suffices to have the following. On each pair
  occurring in a triple of distinct sites in an open disk of radius
  $1/\sqrt2$, all internal centers of the two layers are within
  Euclidean distance $\delta$ of some grid.

The [four-class example](../../../local/d7-four-shift-fibers.md)
attains the bound. The tolerance is existential.
The [six-site dichotomy](six.md) proves grid forcing directly near
the projected paired arrangement, including a necessary square exception.
The [audit](audit.md) checks the original rotation and perturbation
proofs. The [metric-label lemma](metric.md) and its [rational tests](verify.py)
remove the need for parity of triangle sums. The [local proof](local.md)
explains the second condition. Below is a common algebraic construction
and the proof of the first condition.

## Completion on all cube classes

Use the [cube classes and opposites](../../lead/layers/rotation.md)
$A=x+U\mathbb Z^7$ and $A^*=x+U\mathbf1/2+U\mathbb Z^7$.
Say two classes are compatible if their union lies on some grid.
This holds whenever the two corresponding layers lie on a grid.
Indeed in its frame the two matrices have half-integral entries,
by the row argument of the rotation proof. The same row types show
that compatibility is invariant under replacing either class by its
opposite, since $U\mathbf1$ is integral in that frame. Each class
and its opposite are distinct, and form a compatible pair.

Include opposites even if unused. On compatible pairs use exactly
the distance $K$ of the rotation proof. It is intrinsic to the
classes. The parity $\chi(A)+\chi(B)$ there equals the parity of
$4|x-y|^2$ for arbitrary $x\in A,y\in B$, so the definition is
independent of which grid witnesses compatibility.
For incompatible pairs choose one representative in each two-class
orbit $\{A,A^*\}$. Between representatives of two incompatible
orbits choose distance three, then set the distances on the other
pairs by complementation. This is a symmetric assignment and
$$
 K(A^*,B)=7-K(A,B)
$$
on all pairs. On incompatible pairs one may interchange the roles
of three and four for any orbit pair.

This $K$ satisfies the [weaker metric hypotheses](metric.md)
even though its triangles can have odd perimeter. A distance seven
means opposite classes, so a triangle using it has perimeter 14.
Otherwise every side is at most six. For a perimeter above 14 at
least two sides must be at least five. On either such pair the
classes lie on the half-grid **in the frame of either member**
after translating its origin to zero. This follows from §3 of
the rotation proof, which gives only halves and integers for all
displacements in both frames whenever $K=k\ge5$. Thus at the
common vertex of two such sides there is a single grid containing
all three classes. The original perimeter bound on a common grid
now applies, since the distances are intrinsic on compatible pairs.
This proves the perimeter bound in every case. Applying it with
one vertex replaced by its opposite proves each triangle inequality.
Zero distance occurs just for equal classes.

## The exact condition

For equal or compatible classes, every required planar gap follows
from the actual layer parities by §§3–4 of the rotation proof.
Incompatible classes can occur only at squared distances at least
$5/4$ under the first hypothesis. This is sufficient for either
assigned value, three or four. Thus the metric-label lemma gives
the same finite projected count, and the same bounded-tile argument
gives upper number density one.

A still weaker exact condition follows from the freedom of choosing
three or four. For each incompatible pair of two-class orbits it
suffices that all its cross-pairs have projected square at least one,
and that **one** of the two sets of cross-pairs
$$
 (A,B),(A^*,B^*)\qquad\text{or}\qquad (A^*,B),(A,B^*)
$$
has every square at least $5/4$. Assign three to this set and four
to the other. Conditions involving absent classes are vacuous.

## Why parity matters for a common grid

Even three layers fitting pairwise grids need not fit one grid.
Take all three translation lattices equal to $D_7$, and take shifts
$$
 0,\qquad e_1/2,\qquad e_1+(e_1+e_2+e_3+e_4)/4.
$$
The first pair uses the standard grid. For the other pairs the
displacement, modulo signed integer coordinates, has four specified
quarters with signs. An orthogonal four-by-four Hadamard matrix
divided by two and extended by the identity maps its patterned
quarter part to a single half-step by a choice of column signs,
and maps all integer vectors into the grid. The three displayed
points have four times their pairwise squared distances $1,7,3$.
These are all odd, impossible on one grid by reduction modulo two.

The squared distances between the corresponding lattice translates
are $1/4,3/4,3/4$ by rounding with parity correction when needed.
The projected squares $7/4,5/4,5/4$ therefore give a packing.
The circumradius squared is $25/52<1/2$, so all three pairs are
relevant even for the local test. Their compatible $K$ distances
are $1,3,3$. This illustrates why pair-dependent grids can require
the parity-free version. By compactness of the orthogonal group the
three fixed shifts also cannot be fitted to one grid with errors
tending to zero.
