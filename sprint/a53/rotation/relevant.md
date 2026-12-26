# The explicit threshold needs only relevant pairs

Call a pair relevant if it belongs to a triple contained in some
open radius-$R$ disk, $R=1/\sqrt2$. It suffices to impose the
[exact grid condition](README.md) only on relevant pairs with
projected square below $1.2499$. In the abstract version of the
[explicit theorem](sharp.md), it suffices to require the lower
square $1.2499$ on relevant weak pairs, retaining the universal
lower square $1/4$ on other weak pairs.

Keep the same global metric completion on all classes. Select and
test negative triples only on the relevance graph, as in the
[local argument](local.md). The following verifies every use of
the possibly missing weak-pair bound.

## Corners and blocks

Every mixed or other interior corner has its three vertices
strictly within $R$ of the corner. The same holds for any fourth
selected competitor in that circumdisk. Thus all their pairwise
comparisons are available and all corresponding cuts can be made.
On circular arcs each compact cut uses just its own label and the
circle endpoint estimates. Distinct selected bearings are uniformly
separated even using just the unconditional minimum $1/2$ between
neighbors, since $\sqrt2-1<1/2$.

Two compact neighbors or possible negative-block endpoints at the
same center have their pairwise comparison as well. If the mutual
square is below $1.2499$, every side is at most $1.2$ so a disk
of radius $1.2/\sqrt3<R$ suffices. For an acute triangle use its
largest angle, at least $60^\circ$. Otherwise take the longest
edge as diameter. Thus the compact feet, blocks, and grouped-sector
exclusions have all necessary comparisons. A negative block with
overlapping loss angles also has an actual common point of the
three open $R$-disks, so the three edges are present.

## Multiplicity

A hypothetical retained triple off boundaries at $z$ is relevant
on all three pairs. Companions have their actual support cuts.
The only remaining possible comparisons concern a companion and
another site. For comparisons used in the cyclic and split-order
tests at angular distance at most $125^\circ$ we can use the
[relevance observation](../../a60/variable.md#2-multiplicity-needs-only-the-tested-pairs).
Here are the details.

For a supported original with radius $d>D=.6$ put $a=R-d$.
Its companion radii are at most $R+a/3$. For the first kind this
follows from
$$
 d^2+\tfrac54(1-\sqrt2d)=R^2+Ra/2+a^2\le(R+a/3)^2
$$
since $a\le3R/16$. For the second kind use $d\le.633$ and
companion radii at most $.715$. Choose the parent corresponding
to the larger such $a$ if the comparison involves two companions.
When the comparison is with its own parent the edge already exists.
Otherwise the parent is a distinct third site. Move $z$ by distance
$a$ along the angular bisector toward the pair. For either site
of the pair with radius $u\le R+a/3$ the new squared distance is
at most
$$
 u^2+a^2-2ua\cos(62.5^\circ) < R^2.
$$
This follows by convexity from $u=0,R+a/3$ and
$2R/3+10a/9<2R\cos(62.5^\circ)$ for $a<.108$.
A slight shortening also puts the parent strictly within $R$.
Thus the pair is relevant.

For angular distance greater than $125^\circ$, the actual angle
already exceeds the required lower bound. In the first-kind tests
the cross-comparisons with companions have reference squares at
most one, and their **upper endpoint** squared radii used in the
angular tests are at least $.36$. Hence these required bounds are
at most $G(.36,.36,1)<120^\circ$ by monotonicity on the test
ranges (for smaller reference squares simply compare first to one).
In the second-kind tests only weak pairs could lack their bound.
These compare a companion to another original site, with angular
lower bound at most $G(.715^2,R^2,1.2499)<125^\circ$. This last
comparison and the relevance inequalities are among the checks in
[the explicit replay](sharp.py). Therefore the same angular
exclusions hold. The negative original signatures control all
required lower radii independently of companions.

## The missed coverage disk

In the [disk calculation](sharp.md#a-disk-of-missed-second-coverage)
the only issue is whether the test site $q$ is joined to the apex
and the nearer base end. A base end itself has the required cuts,
so assume $q$ is a fourth site. As there, $x\ge0$, $|q-Z|<.711107$.
Even without relevance its distance to the actual apex is at
least $1/2$. Consequently
$$
 W\le.15165+1.19y,\qquad W\ge2y-.7506,
$$
by the same displacement estimate as there. This yields
$-.117<y<1.114$. Thus against the nearer actual base end
the squared distance is at most $.501^2+1.114^2<1.5$,
since $0\le x<.712$. The distance from $q$ to the actual
apex is below $1.117$ and the remaining side has square at most
$1.28$. A triple with largest side strictly below $\sqrt{1.5}$
fits in an open $R$-disk by the same largest-angle argument.
Both required edges are present. This verifies all the disk
exclusions, so its unique nearest site is the apex and the sum
of the disjoint disk areas still pays for every negative group.

All these conditions pass to every finite subfamily since removing
sites can only remove relevant pairs. The finite estimate thus
gives the claimed density bound.
