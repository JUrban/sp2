# A local hypothesis suffices for the neighborhood theorem

The common translate in the [perturbation theorem](README.md) can be
dispensed with. The same sharp conclusion holds under the following
pair test, with a possibly smaller absolute tolerance $\delta>0$.
Keep a common $D_7$ translation lattice, but choose the shift
$w_p\in\mathbb R^7/D_7$ separately at every projected site $p$.
Call a pair relevant if it belongs to a triple of distinct sites
contained in an open disk of radius $R=1/\sqrt2$. Require only
$$
 p,q\text{ relevant}\quad\Longrightarrow\quad
 \operatorname{dist}_\infty(w_p-w_q,\tfrac12\mathbb Z^7)
 \le\delta .
$$
Here the distance is well defined since $D_7$ is contained in the
half-grid. As a simpler sufficient condition, one may impose this
test on all pairs at projected distance below $\sqrt2$.

## Lifting along short paths

Join the relevant pairs in a graph.
Every such oriented edge has a unique nearest half-grid displacement
modulo $D_7$ for $\delta<1/4$. Use the Hamming weight of its binary
part to decide selection. At weight zero use its integer parity for
the short-edge test. Reverse orientation has the same tests.

On the vertices at graph distance at most two from any fixed root,
subtract the root shift and sum along paths of length at most two.
This writes each shift as a half-grid position plus a vector of sup
norm at most $2\delta$, modulo $D_7$. Choose one path for each
vertex. The resulting label differences on **every** graph edge in
this neighborhood agree with the nearest displacements on those
edges, since $4\delta<1/4$ suffices for uniqueness. Thus each of
these neighborhoods can be analyzed with one origin and tolerance
$2\delta$. All projected pair bounds for vertices of this neighborhood
hold with the lifts, even for pairs outside the graph. The labels
need not be continued consistently around long cycles.

## Where the lifts are used

Make bisector cuts **only** on selected graph edges. Untested
pairs impose no cuts. The projected separation is still at least
$1/2$ even for untested pairs by the $D_7$ covering radius. Indeed
nearest rounding with maximum coordinate error $m$ and optional
parity correction on such a coordinate gives an internal square at
most $7m^2+1-2m\le7/4$ on $[0,1/2]$. Thus all local counts remain
uniformly bounded.

In the assignment and [area estimates](ledger.md) A negative triple need only be
defined on three pairwise joined vertices. For a loss all three
vertices are within $D$ of the observation point. Even the block
eligibility condition with $x,y<C$ and
$\gamma<f(x,D^2)+f(y,D^2)$ implies that $q,r$ lie within $D$ of
a common point on the radius-$D$ circle about $p$. Every interior
mixed corner is witnessed by three points each at radius less than
$R$ from one point. The same is true including any fourth competitor
in their closed circumdisk. Thus the group and transfer choices
agree at all the vertices involved. All comparisons at a single
star are available in the lift at that site.

For the multiplicity proof a retained triple consists off boundaries
of three pairwise joined vertices. Its companions belong to the
graph neighborhood of radius two from any one of the three. Thus
the same exclusions apply. All constants in the angular and
multiplicity estimates remain uniform.

Finally, in the proof of (5) in the [local summation argument](README.md)
choose a base endpoint $p$ of the offending critical triangle.
Every site whose retained sector can cover a point of the radius-$1/20$
disk about the circumcenter lies at distance at most
$$
 0.633+1/20+1/\sqrt2 < \sqrt2
$$
from $p$. More specifically, each such covering site and all three
triangle vertices belong to the same open $R$-disk centered at the
covered point, off boundaries. Thus every such covering site is
joined directly to $p$ or is $p$. These sites and their defining
neighbors therefore belong to the same radius-two graph neighborhood. In particular all sites
of the limiting square sector or second mixed triangle are in the
lift, with shift errors tending to zero. This supplies every label
and displacement needed for the [contact](contacts.md) and
[paired area](pair.md) comparisons. Convergence of the nonnegative
slacks uses their already established local estimates. The bounded
overlap and summation concluding (5) and (4) are geometric and
unchanged.

## Example separating the hypotheses

For any positive tolerance take irrational
$0<\theta<\min(\delta/2,1/16)$, set $h=\sqrt{1/4+\theta}$ and
$w=(1/2,\ldots,1/2)$. At every $(hj,n)$ for $j,n\in\mathbb Z$
put the shift
$$
 (j+2n)w+j\theta e_1 .
$$
At a horizontal step the internal square is $7/4-\theta+\theta^2$
since a half-integer tie corrects parity. At two horizontal steps
the internal square is $1-4\theta+4\theta^2$ by correcting the
parity of the all-ones vector in coordinate one. Thus the full
squared distances are at least two in both cases. The vertical
step has internal square one. A vertical plus one horizontal step
has the same internal square as a single horizontal step. All other
pairs already have projected square at least two.

Every pair of projected distance below $\sqrt2$ differs by at most
two horizontal steps, so its label difference is within $2\theta$
of the half-grid. There are genuine tested triples, for instance
three consecutive horizontal sites. The shifts are dense modulo
half-steps in coordinate one, so no common translate has all errors
smaller than $1/4$. The full number density
$1/(2h)=1/\sqrt{1+4\theta}$ approaches one.
