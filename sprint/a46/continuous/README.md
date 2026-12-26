# Continuous class distances for D7 layers in dimension nine

**Planar theorem.** Give the sites of a finite planar set $F$ arbitrary classes, with two parities per class. Let $K$ on the classes be a real metric whose nonzero distances belong to $\{3\}\cup[4,7]$, with every triangle perimeter at most 14. Require squared gaps of at least one within a class, at least two for equal parities within a class, and at least $2-K/4$ between different classes. Then
$$
 |F|\le2\,\mathrm{area}\!\left(\bigcup_{p\in F} B(p,1/\sqrt2)\right).
$$
There is no integrality, perimeter parity or Hamming representation assumption. The equivalent triangle conditions below admit a relaxation on the long edges. This includes all the four-label examples of [the rotated theorem](../../lead/layers/rotation.md).

## Direct triangle criterion

Select all same-class pairs. Select also certain pairs of distinct classes, requiring every projected squared gap across each such class pair to be at least $T=5/4$. For each unselected class pair $A,B$ specify a symmetric lower bound $h_{AB}\in[1/4,1]$ on all its projected squared gaps.

For three distinct classes use the following rules.

1. With two selected pairs the remaining $h$ is at least $1/2$.
2. With one selected pair the other two $h$ values sum to at least $5/4$.
3. With no selected pair the three $h$ values sum to at least $5/2$.

Indeed set $K=3$ on selected class pairs and $K=8-4h$ on unselected pairs of distinct classes. Rule 1 corresponds to the triangle inequality and rules 2 and 3 to the perimeter bound. All other inequalities are automatic.

**Relaxation.** In rule 2 the sum need only reach $L=561/500$, and this is needed only if some squared gap on the selected pair is at most $C=36/25$. This allows the four-label examples by selecting the pairs of original distance at most three. Original distances one or two give projected squared gaps at least $3/2>C$, and rule 2 for an original distance three follows from the original perimeter bound.

The [proof](proof.md) extends the binary angular allocation to this triangle criterion. Applying the planar theorem in growing windows gives upper planar density two and hence upper number density one for complete $D_7$ layers at separation $\sqrt2$, by [the cube count](../../a01/README.md).

## Common-frame continuous shifts

Use the shift classes modulo $\mathbb Z^7$ in common coordinates, with the two $D_7$ cosets in a class as parities. Write $S_{AB}$ for the sum of absolute coordinate rounding errors. One direct sufficient criterion is as follows.

* On pairs with $0<S<311/250$ require squared planar gap greater than $36/25$. For $311/250\le S\le3/2$ require at least $5/4$.
* For every triple of classes with all $S>3/2$ require
$$
 \sum_{\text{three pairs}} (S-2)_+\le1.
$$

In fact select $S\le3/2$ and set $h=1-(S-2)_+/2$ on the others. If $m$ is the maximum rounding error, the squared internal distance is at most $mS+1-2m\le1+(S-2)_+/2$. This gives the required lower bound. Integral edges have the usual parity constraints. Every coordinate contributes at most one to a triangle sum of $S$. Also $S$ is a metric on the shift classes. Thus two selected pairs force the third to have $S\le3$, giving rule 1. For rule 2 the selected pair can be taken to have $S\ge311/250$. The remaining two values sum to at most $7-311/250$, and each is at most $7/2$, so the sum of their positive excesses over two is at most $3-311/250$. The corresponding $h$ values therefore sum to at least $L$. Rule 3 is the assumed triple test.

The first condition holds automatically whenever the coordinatewise nearest integers for each such pair can be chosen to have even sum. Indeed the squared internal distance is then the sum of squares $Q$ of the rounding errors. We have $Q\le S/2\le3/4$. For $S<311/250$, maximizing this convex sum over coordinates of magnitude at most $1/2$ gives
$$
 Q\le \frac12+\left(\frac{311}{250}-1\right)^2<\frac{14}{25}=2-C.
$$
This suffices even if a parity correction would be needed on some other pair of larger $S$.

In particular the triple test holds automatically if no $S$ lies strictly between $3/2$ and two. Thus the result permits continuous shifts on the large-distance side, including arbitrary triples with all $S\ge2$. The first condition is automatic on the half-grid. It can be weakened pointwise by applying the direct triangle criterion, which allows the actual projected gaps to improve the lower bounds $h$.

For example take the three shifts $0,t,2t$ with $t=e_1+\mathbf1/3$. Each pair has $S=7/3$ and squared internal distance $10/9$. Place them over an equilateral triangle of squared side $8/9$. Its circumradius is below $3/5$, so the negative-triple exclusion in the proof is active. The shifts are separated from the half-grid in every coordinate. Small independent perturbations are allowed on enlarging the triangle slightly. Repeating these triples at large period gives an infinite example. The bound is sharp by [the four-class construction](../../../local/d7-four-shift-fibers.md).

The [local continuous tolerance theorem](tolerance.md) permits small errors, graph choices per projected edge and arbitrary shifts on the negative triples subject to a deficit test. Its proof uses [a relative contact lemma](contact.md) for two tiles on different translates of the half-grid.

A [second result for continuous clusters](clusters/README.md) allows arbitrary parity and rounding sums up to $1/2$ within clusters. It gives area at least one **individually** with a smaller baseline disk.

The [triangle-sum cluster theorem](large/README.md) increases this to rounding sum one via a variable radial cutoff and redistribution of charges across a single triangle. It also gives a purely geometric planar statement.

The [combined three-edge theorem](combined/README.md) needs only triangle tests and no partition. In particular it allows arbitrary rounding parity when $S<1/2$ together with the ordinary even-rounding criterion when $1/2\le S\le3/2$, and all large shifts $S\ge2$.

The [ordinary Voronoi theorem](caps/README.md) allows independent rotations and removes every large-$S$ restriction. At each site with nearest projected distance below $1/\sqrt2$, choose one nearest neighbor. The test only concerns pairs of that neighbor with another site in the unit disk, all three having the same translation lattice. It suffices that $S\ge1/5$ or the squared projected gap is at least $6/5$.

The [gluing theorem](gluing.md) combines the ordinary and twofold methods across several groups of sites. Its overlap test handles the [six-layer obstruction](../../a07/general2/motif.md) even though a single three-edge labeling is impossible there. It also gives sufficient conditions using only cross distances, permitting independent shifts and orientations and some groups requiring no tests at all.

Equality results are available for the [continuous-shift three-edge corollary](combined/equality.md), the [ordinary nearest-neighbor test](caps/equality.md) and [automatic gluing](gluing.md#periodic-equality-for-automatic-gluing).
