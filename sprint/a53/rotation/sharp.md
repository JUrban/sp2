# A uniform improvement of the short-pair threshold

There exists $\eta>0$ such that the [exact short-pair condition](README.md)
suffices with $5/4$ replaced by $5/4-\eta$. Thus there is room on
both sides of the distance threshold for restricting grid checks.
The proof also works abstractly with the [metric labels](metric.md)
and distinguished pairs of opposite classes. Use their exact
separation bounds except on a set of unordered class pairs called
weak, invariant under either opposite and all of distance three
or four. On a weak pair impose only the squared planar separation
$5/4-\eta$. The conclusion is the finite planar inequality with
$R=1/\sqrt2$. For the layer theorem use incompatible pairs as weak.

## Negative critical triangles

Keep every selected cut with $K\le3$, including those on weak
pairs. The [perturbation ledger](../binary/ledger.md) applies with
[the metric tests](metric.md) and uniform error $\eta$. Only
distance-three weak pairs can lose anything on a lower square.
In particular no new single-class interior corners are possible.
Writing $m$ for the multiplicity of the retained pieces,
$V=\bigcup_{p\in F}B(p,R)$, and $d_U=\operatorname{area}(U)-1/2$
for each grouped critical triangle, we therefore have
$$
 2|V|-\#F\ \ge\ \int_V(2-m) -
    \sum_{U:d_U<0}|d_U|,\qquad 0\le m\le2\quad\text{a.e.}
$$
In this formula $|V|$ denotes planar area.

Every $U$ counted in the sum has a weak pair from its base class
to the apex class, and $|d_U|=O(\eta)$ uniformly. Indeed the
squared sides have lower bounds $1,5/4-\eta,5/4-\eta$ and
upper bounds $1.02,1.28,1.28$ respectively. Area increases
strictly with each square on this acute box, with bounded derivatives.
Thus for $\eta\to0$ all such triangles converge, up to rigid
motions, to
$$
 a=(-1/2,0),\qquad b=(1/2,0),\qquad c=(0,1).
$$
Write $A$ for the common class of $a,b$ and $C$ for that of $c$.
Then $K(A,C)=3$.

## A disk of missed second coverage

Use coordinates centered at the actual base midpoint, apex above,
and take $Z=(0,3/5)$. For every sufficiently small $\eta$ there is
a **fixed** radius $r>0$, independent of $\eta$ and the family,
such that on $B(Z,r)\subset V$ every retained site must be the apex,
off boundaries. To prove uniformity suppose otherwise, take
$\eta\to0$ and test points tending to $Z$ covered by a distinct
retained site $q$. The points are inside the apex disk for all
late terms since $|Z-c|=2/5$ in the limit. No site selected
against the apex can contribute, since their mutual distance is
at least one and the apex is strictly closer. Thus $q$ is different
from all three vertices.

Pass to a subsequence and reflect if necessary. Write $q=(x,y)$,
$x\ge0$, for its limiting position. Fix the distances
$k=K(q,A),l=K(q,C)$ along this sequence. We have
$l\ge4, k\ge1, k+l\le11$ by selection and the perimeter bound.
Put $W=x^2+y^2$. The radius test and the distances to $b,c$ imply
$$
 W\le .14+1.2y,\qquad W\ge 1.75-k/4+x,
 \qquad W\ge 1-l/4+2y.
$$
We now exhaust all possibilities, using that weakness of $A,C$
also passes to either opposite.

* If $k=7$, the class of $q$ is opposite to $A$. Its squared
  gap to $c$ must be at least $5/4$ in the limit. But
  $(R+2/5)^2<5/4$.
* If $l=7$, the class of $q$ is opposite to $C$. Its squared
  gap to $b$ must be at least $5/4$ in the limit. Hence
  $W\ge1+x$, and the displayed inequalities give
  $$(.86+x)/1.2\le y\le .89/.8=1.1125.$$
  Thus $x\le.475$. Also $x^2+(y-1)^2\ge1/4$ implies
  $x>.41$, using $43/60\le y\le1.1125$. Now
  $W-1-x\le .41^2-.41+1.1125^2-1<0$, a contradiction.
* Otherwise increase the two indices as needed to $(6,5)$
  or $(5,6)$, relaxing the inequalities. In the first case
  $.11+x\le1.2y$, $y\le .4875$, so $x\le.475$. This gives
  $(x-1/2)^2+y^2\le1/4+.4875^2<1/2$, impossible.
* In the second case $.3+x/1.2\le y\le.8$ and $x\le.6$.
  Then $x^2+(y-1)^2\le x^2+(.7-x/1.2)^2<1/2$ by convexity
  and the two endpoint values, also impossible.

This proves the uniform assertion, using only the two exact
opposite identities in the first two cases. No sector classification
or pairing estimate is required.

## Summation

Take $r<.05$. These disks have overlap bounded by an absolute
integer $N$ since their base vertices and apices are all within
distance two of any covered point, and the sites are $1/2$-separated.
Consequently $\int_V(2-m)$ is at least $\pi r^2/N$ times the
number of negative critical triangles. For sufficiently small
$\eta$ this absorbs all their negative parts, proving the theorem.
