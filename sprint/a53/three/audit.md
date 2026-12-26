# Independent audit of line and three-axis rotation arguments

I found no missing hypotheses in the [planar line proof](../../lead/line/README.md)
at `7ab81ad`, the [three-dimensional estimate](../../lead/line/three.md)
at `afaec37`, or the [four- and five-frame exclusions](../../a01/three/README.md)
as of `74a4ef1`. Here are my checks.

## Independent planes

* For a nondiscrete group a nonzero vector tending to zero and
  its perpendicular of the same length give full-rank square
  subgrids in that plane. In a discrete group nearest rounding in
  the two perpendicular minimal vectors leaves norm at most
  $1/\sqrt2$ times the minimum, hence zero. Both inclusions
  rely on the quarter-turn symmetry of the two integer grids.
  The index of either subgrid equals the reciprocal area, with
  neither containing a smaller fundamental square than the sum.
  An index below five would force denominators at most four, for
  which the norm-one equation has only coordinate solutions.
* After independent near-minimizers are chosen on all mismatching
  planes, let $p,q$ be the two required parities for the sums of
  remaining integer entries. For any proposed difference $z$ with
  parity $p-q$, choose a vector $y$ with parity $q$ on a common
  coordinate and use $z+y,y$. At least one such coordinate exists.
  This proves sufficiency even with just one common line and
  allows passing to infimal costs by a sequence. Odd signs and
  coordinate permutations preserve parity.
* When $3-c>0$, $w_c(t)$ is convex by two differentiations.
  The parity allowance follows from
  $w_c(t)-t^2=4(1-t)t^2/(3-c+4t)$ and the strict lower bound
  $Q>3-c_e+4m$. Equality of some heights, arbitrary differences
  of integer lifts, and $m=1$ are all allowed. The per-plane
  sum for sizes $n_i$ is twice the sum of $\lfloor n_i^2/4\rfloor$
  plus $2/5$ times the number of cross pairs. This gives exactly
  the displayed table. Two varying planes would already lose
  at least 4.8.
* In the surviving $3+2$ case $w_{2/5}(1/4)=11/96$ and
  $\psi(1/4)=299/672>2/5$. The argument pinning phases at a
  vertex of an affine distance domain remains valid with repeated
  phases. Since the inequalities are strict, near transitivity and
  the impossibility of three mutually far phases give a cut,
  allowing one part empty. Each cross count is at least eight.
  The within counts have sum at least 26, so the total would be
  at least 74 in place of at most 72.
* For four equal lattices, the hypothetical fifth center may be
  copied by this common lattice because each original layer is
  invariant by those translations. Its copies are distinct and
  mutually separated even at repeated heights. For infinitely
  many occurrences, local finiteness of heights follows either
  from the span result on every five or beforehand by picking
  an internal point of each layer in a uniformly bounded ball.
  The count per interval with a strict span threshold allows
  equality at each half-step.

## Three-space cost

* In the orthogonal complement of the maximal linear subspace
  of the closed sum, discreteness follows by the direction limit
  and nearest integer multiples. The orthogonal projection agrees
  there with the intersection. Full span in that complement follows
  by projecting the coordinate vectors. Thus duality on this
  lower-dimensional lattice loses no continuous directions.
* Each shortest vector extends to a basis of its lattice by
  primitivity. In the successive projected lattices a lift of the
  next projected shortest vector may have its component along
  the previous shortest reduced into the half interval. Squared
  length minimality gives the $3/4$ factor. Orthogonal corrections
  for integral dual pairings sum their squared costs even if the
  successive lifted basis vectors are not orthogonal. The product
  of projected lengths is the covolume.
* Rank two is impossible. The integer cross products give the
  third independent direction after applying the transpose of
  an orthogonal matrix, with a possible sign. The column determinant
  is $|u\times v|^2=ab$. Thus the least denominator divides
  this integer and the full-index condition applies. Reducing
  three squares modulo four excludes even least denominators.
  Squared length one or four in the intersection would give an
  axis since both the vector and its inverse image are integral
  vectors of that norm.
* For the short list at $k\ge5$, $a=3,d=0$ forces norm square
  four, and $a=3,d=1$ forces $ab=8$. For $a=2,d=0$ possible
  $ab$ are $4,6,8,12$. For $a=2,d=1$, the complete list is
  $3,9,11$. The surviving denominator choices equal $ab$, so the
  estimate $1/2+3/k$ is correct including the endpoint $5/6$.
* For $k=3$ each row and column has exactly one entry of magnitude
  one after multiplying by three. The two magnitude-two terms
  in each zero dot product must have the same sign. Symmetry of
  the off-diagonal signs and negative sign product follow, allowing
  simultaneous row and column sign changes. The rank-one reduction
  modulo three used in [the three-class proof](README.md) is an
  independent check of the same classification. The grid sum
  contains the added diagonal generator because $-2$ is invertible
  modulo three. On the doubled torus the three shifted square
  terms in each coordinate have convex sum between antipodes,
  and at each breakpoint the three absolute distances are
  $1,1/3,1/3$. The displayed example simultaneously realizes
  that upper bound for every common choice of translation.
* In the two-frame nonexceptional case the budget is exactly
  80. Stretching a nonconstant height set produces strict demand
  on some pair and all bounds still apply under the strict span
  condition. If all heights coincide, the height column itself
  loses six.

## Four or five frame classes

With five singletons equality would require every pair to share
an axis with weight one there, impossible on a triangle sharing
that axis. If an H triangle had more than one shared line in its
incidences, all three lines would be distinct and orthogonal, making
the frames identical. For $2+1+1+1$ an axis shared by $r$ singletons
with the repeated frame gives savings $1,2,4$ for $r=1,2,3$.
The singleton comparisons within such an axis were charged $7/5$
and are indeed H. They cannot belong to another shared-axis group
since two axes determine a full three-frame. The identical pair's
nominal cost of three already allocates one per shared axis. Thus
all deductions are disjoint. The two final bounds simplify to
$125/9$ and $77/6$ respectively, both below fourteen. The
denominator-nine argument for three D incidences also follows
from the numerator-residue test of the three-class proof.
