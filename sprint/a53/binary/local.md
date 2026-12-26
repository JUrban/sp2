# A local hypothesis suffices for the neighborhood theorem

The common translate in the [perturbation theorem](README.md) can be
dispensed with. The same sharp conclusion holds under the following
pair test, with a possibly smaller absolute tolerance $\delta>0$.
Keep a common $D_7$ translation lattice, but choose the shift
$w_p\in\mathbb R^7/D_7$ separately at every projected site $p$.
Require only
$$
 |p-q|<\sqrt2\quad\Longrightarrow\quad
 \operatorname{dist}_\infty(w_p-w_q,\tfrac12\mathbb Z^7)
 \le\delta .
$$
Here the distance is well defined since $D_7$ is contained in the
half-grid. No comparison at projected distance exactly $\sqrt2$ is
required.

## Lifting along short paths

Join pairs of projected distance strictly below $\sqrt2$ in a graph.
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

In the assignment and [area estimates](ledger.md) every cutting
bisector comes from a graph edge. A negative triple need only be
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
from $p$. These sites and their defining neighbors therefore belong
to the same radius-two graph neighborhood. In particular all sites
of the limiting square sector or second mixed triangle are in the
lift, with shift errors tending to zero. This supplies every label
and displacement needed for the [contact](contacts.md) and
[paired area](pair.md) comparisons. Convergence of the nonnegative
slacks uses their already established local estimates. The bounded
overlap and summation concluding (5) and (4) are geometric and
unchanged.

## Example separating the hypotheses

For any positive tolerance take planar sites $(j\sqrt{1+2\theta},0)$
for $j\in\mathbb Z$ and shifts $j e_1+\theta j e_2$, with irrational
$0<\theta<\min(\delta,1/8)$. The only graph edges are consecutive
pairs. Their internal distance has square $1-2\theta+\theta^2$
by correcting parity at the second coordinate. The total squared
distance on an edge is $2+\theta^2$. No other pairs impose
constraints. The shifts are dense modulo half-steps in coordinate
two, so no common translate has all errors smaller than $1/4$.
This example only illustrates the distinction between the hypotheses.
