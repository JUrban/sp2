# Angular audit and a perturbation ledger

I found no gap in the [binary area proof](../../a46/hybrid/binary/area.md)
or its [description of limiting stars](../../a46/hybrid/binary/slack.md).
Here are precise changes for perturbations near the half-grid. This
note uses the same $D,R,T,C,\beta,f,A,J,L,G$ and the same finite
strict tests as the binary proof.

Suppose the shifts are within $\epsilon$ of a common translate of
$\tfrac12\mathbb Z^7$ in sup norm. Use the labels of the nearby
half-grid shifts. Select all pairs of Hamming distance at most
three. For all assertions below $\epsilon$ is sufficiently small,
uniformly in the finite configuration. The [rounding inequalities](pair.md)
give the limiting lower bounds on projected squares with errors
tending uniformly to zero. A same-label opposite-parity pair still
has square at least one, exactly.

## Assignment

Use the [binary assignment](../../a46/hybrid/binary/README.md)
with the following convention. Short means squared length $X<T$
**and equal binary label**. Other compact directions have squared
length at most $C$ and are called ordinary. Long means square above
$C$ and below two. An ordinary direction has either the same label
and square at least $T$ or Hamming distance three and square at
least $T-o(1)$, by the other label bounds. Selected sites at a
common vertex have mutual square at least $1/2-o(1)$ by the
Hamming triangle inequality. Hence all compact feet are strictly
active, since $C-1<1/2$. Distinct selected bearings are separated
uniformly, since all their distances from the given site are in
$[1,\sqrt2]$. There is a uniform finite bound on the number of
sites in every fixed-radius neighborhood by planar separation.

A mixed triangle must have the short side between equal labels
and its third vertex of different label, still selected from both.
Only these triangles can be critical, with thresholds $X\le1.02$,
$Y,c\le1.28$. A corner with two or three equal-label neighbors
is discussed separately below when all three labels agree.

The multiplicity bound remains two. Here are details accounting
for the non-strict endpoints in [the proof](../../a46/hybrid/binary/multiplicity.md).

* At a short-side sector $1\le X<T$ and the upper radius $R$ are
  unchanged. The projection, right-angle bound and same-label
  companion radius estimate remain exact. For critical sectors the
  sides $Y,c$ to the different label are at least $T-o(1)$.
  The strict projection inequalities extend by continuity on the
  closed parameter boxes, and $L(1.02,1.28,1.28)<0.633^2$.
  Thus both types of supports still have their stated bounds.
* In a hypothetical retained triple, use a sequence with
  $\epsilon\to0$. Its negative labels and those of the companions
  can be fixed on a subsequence. All these points are distinct by
  their labels or parity. Their limiting radii stay nonzero by
  the incident pair distance bounds, as in the original proof.
  Every remaining distance comparison at the limit is exactly
  the weak comparison used there. In particular comparisons
  requiring a square $1/4$ can be omitted exactly as before.
* The right-angle comparison is closed. For the one-companion
  case the bounds $D^2\le u\le1/2$ and $u\le v\le0.75^2$ are
  also closed. The cyclic-order or separated-arc tests use strict
  final inequalities, so exclude even this limit. No generic
  position hypothesis is required since these tests sum weak lower
  bounds on angular distances. Every pair kept in a cyclic-order
  test has a positive angular lower bound after taking the allowed
  upper radii. Without a supported site the farthest-site exclusion
  at radius at most $D$ already gives the contradiction, off ties.

## Corners of mixed labels

The $X,Y,c$ boxes for a mixed corner with short $X$ now have
$1\le X\le T$, $T-o(1)\le Y,c<2$. The triangle remains acute,
and $L(X,Y,c)\ge25/64-o(1)>D^2$. The intersite grouping and transfer
require no fourth selected competitor only for $Y\le C$, $c\le1.6$,
up to swapping the two short-side endpoints in the grouped case.

For clarity, that geometric exclusion is strict on the required
closure, including $X=T$. In a hypothetical limiting example,
$L(X,Y,c)\le L(T,C,1.6)<1/2$. Let $p,s$ be the equal-label
endpoints, $t$ the third vertex. A fourth selected competitor has
distances below $\sqrt2$ to all three. If selected at $p$ or $s$,
it is selected at both and cannot have their label, since one of
their parities would match. Hence its gaps to both have square
at least $T$ and to $t$ at least $1/2$. If selected only at $t$
it has gap square at least $T$ to $t$ and at least $1/2$ to both
others. Thus all three gaps have square at least $1/2$ and on each
of $pt,st$ at least one gap is at least $T$ in square. This uses
only Hamming distances.

As in [the mixed-corner lemma](../../a07/mixed.md), put
$B=\arcsin\sqrt{5/8}$. The half-angle subtended by $ps$ at the
circumcenter is at least $\pi/4$ and those for $pt,st$ are at least
$B$. In the $ps$ sector a competitor would force the corresponding
half-angle **strictly** above $\pi/3$, since the radius is strictly
below $R$ and both new half-angles exceed $\pi/6$. This would make
$X>\min(Y,c)$, impossible even on the closure. In either other
sector the argument of the mixed-corner lemma gives $Y/X$ or
$c/X$ greater than $7/4$, also impossible. This proves exclusion
by compactness for sufficiently small perturbations.

For the other checks the following facts suffice.

* The angular upper bounds $1.06$ and $0.288$, the strict
  noncritical group inequality and all three mixed tests in
  [charge.py](../../a46/hybrid/binary/charge.py) hold uniformly.
  In the limit each rectangle of the finite cover still has its
  positive strict gap. The closure of the noncritical alternative
  has $X\ge1.02$ or $\max(Y,c)\ge1.28$, and the closures of
  the transfer alternatives are exactly covered. The function
  $J$ is continuous at its cutoff. The mixed-corner lower angle
  bound exceeds $0.88$ at the limit, enough even when clamping a
  negative reservation to zero.
* A transfer uses the half-side at the opposite end of the compact
  ordinary edge facing the long edge. The no-competitor argument
  makes that half-side well defined. It cannot be reused, since
  the two incident sides at its endpoint determine the triangle.
  It cannot be part of a grouped corner, since that would require
  the other side also compact. The total transfer cancels over
  all sites.
* Two ordinary compact directions leave a strict gap beyond twice
  $0.288$, and an ordinary compact direction next to a long one
  has gap strictly above $0.5$, beyond even the increased $0.399$
  allowance. Two long directions have uniformly positive gap.
  Between consecutive active normals an intervening circular arc
  contributes the two endpoint half-angles and the arc itself.
  This description applies to a zero-length intervening arc as
  well. At a circle endpoint a long direction has a nonnegative
  half-angle and no reservation. A short one retains its exact
  comparison $A(X,1/2)\le f(X,1/2)$, with equality only at $X=1$.
  The ordinary half-angle exceeds $0.5$. These statements require
  no assumption that a long side contains its perpendicular foot.
  At a circle exit the straight side has positive length up to the
  endpoint, so its signed width toward that endpoint is positive.

## Interior corners of a single binary label

These are new under perturbation. Only a corner at $p$ with a
short edge $ps$ needs a separate estimate. Let $t$ give the other
incident side, with the same label as $p,s$. Two sites have equal
parity and the third has the opposite one. Their mutual distances
are strictly below $\sqrt2$ since the circumradius is below $R$.
The square $Z$ between equal parities tends to two. Their chord
becomes a diameter of the limiting circumcircle, so the two
other squares tend to one by Pythagoras and their lower bounds.
Write them as $1+a,1+b$ with $a,b\ge0$, and $Z=2-d$ with $d>0$.
By (2) in [the rounding estimates](pair.md) the two short edges
bound their endpoint shift differences by $a,b$, respectively.
Consequently $0<d\le7(a+b)^2$.

Put $r=L(1+a,1+b,2-d)$. At the limiting right triangle $r=1/2$
and the derivatives of $L$ in the two unit sides vanish. Hence
$r=1/2+O((a+b)^2)>D^2$. Also
$$
 A(1+a,r)=\pi/4-h a+O((a+b)^2),
 \qquad h=\frac{D^2}{2\beta}>4.
$$
This follows by differentiating $A$ at $(1,1/2)$. The following
two estimates handle all orientations after naming $ps$ to have
square $1+a$.

1. When $st$ is the diagonal, $pt$ is also short. The angular gap
   at $p$ is
   $G(1+a,1+b,2-d)=\pi/2-(a+b)/2+O((a+b)^2)$.
   It strictly exceeds the two short charges for sufficiently small
   $\epsilon$, since $a+b>0$.
2. When $pt$ is the diagonal it is long. The gap at $p$ is
   $G(1+a,2-d,1+b)=\pi/4+b/2+O((a+b)^2)$.
   This exceeds the one short charge for the same reason.

The estimates use the angles **between normals**, so are valid
even with a negative signed half-width on the long side. A
short-side endpoint here still has radius bounded above by $R$
and remaining strictly above $D$. Its reservation is positive
and below $1.06$. No mixed transfer involves the two edges of
this corner.

## Negative blocks and total inequality

The [block proof](../../a46/hybrid/binary/area.md) has strict
comparisons throughout the closed boxes wherever a block is
possible. To spell out the limiting argument, take the Hamming
bounds $a,b,c$ for a fixed negative signature. At a limit of
blocks the side squares satisfy $x\in[a,C]$, $y\in[b,C]$ and
$$
 G(x,y,c)\le\gamma\le f(x,D^2)+f(y,D^2).
$$
All boxes omitted as impossible by the code satisfy a **strict**
reverse comparison even at their boundaries.

* An intervening bearing of a candidate endpoint or a compact
  direction is excluded by the strict empty-block test except
  for the stated integral exception. Its relevant limit box still
  uses $|ps|^2\le1.38$ when that exception is being ruled out.
  Potential endpoints cannot coincide in bearing, since their
  limiting radial range $[1/\sqrt2,1.2]$ has width less than their
  minimum mutual separation $1/\sqrt2$. Two shorter arcs with
  overlapping interiors would therefore have an endpoint strictly
  inside the other, or give the same unordered pair. Thus each
  unordered pair is charged just once, with disjoint block interiors.
* The strict separations $0.399$ and $0.55$ from the compact
  directions and the strict $0.59$ block length persist by
  continuity. This also keeps the exclusion of two exceptions
  in one block and the exclusion of a whole block inside a grouped
  sector. The exceptional direction is integral and too long to
  receive a transfer or belong to a group. Its two charges consume
  less than $0.1$ in all.
* For an upper bound on penetration at the $q$ end, replace $a$
  in $I(x,a)$ by $a-\eta(\epsilon)$ where $\eta\to0$ is any
  uniform error bound for the projected squares. This is equivalent
  to minimizing the actual limiting separation estimate over the
  same $X\in[1,T]$ with a slightly smaller lower bound on the mutual
  square. The same change is made at the other end. The minimum
  over this fixed interval is continuous in the parameters, since
  $G$ is continuous with its cosine clipped to $[-1,1]$.
  Every entering reservation from that side lies in the resulting
  interval from the block endpoint. The loss of available width
  is therefore at most the modified $I$ even without counting
  how many reservations approach that endpoint.
* The integral lower cutoff is reduced from $5/18$ to
  $5/18-\eta(\epsilon)/3$, by the same centroid argument.
  The integrand of the block charge is continuous, including at a
  half-angle cutoff. Hence the integral is continuous in all these
  parameters. The strict comparison with the remaining width on
  every terminal box of the finite test gives a **uniform positive**
  residual for every actual block by compactness.

Now start with the actual retained areas $A_p^{\rm ret}$. Regroup
as in the binary proof. Let $e_p^0$ be the angular slack of
[the individual-star convention](../../a46/hybrid/binary/slack.md)
with **all critical group surpluses omitted**, keeping the entire
angular reservations of those groups. It includes the noncritical
group surpluses distributed equally, any gains from clamped
reservations and the unused width after subtracting the negative
block charges. The preceding estimates give $e_p^0\ge0$.
For the collection $\mathcal T$ of grouped critical triangles put
$d_U=\operatorname{area}(U)-1/2$. The area inequality is
$$
 \sum_p |A_p^{\rm ret}|
 \ \ge\ |F|+\frac{\beta}{2}\sum_p e_p^0+
              \sum_{U\in\mathcal T}d_U .
 \tag{3}
$$
Indeed the six half-side sectors of a critical triangle make up
the whole triangle, and their angular widths sum to $\pi$.
Their actual charge is $\pi-2d_U/\beta$, which may exceed $\pi$.
This is the only term in (3) allowed to be negative.
The proof of cap accounting outside the fully kept sectors applies
verbatim because short endpoints and grouped critical endpoints
all have squared radius strictly above $D^2$.

## Limits of stars with small slack

Take $\epsilon\to0$ with $e_p^0\to0$ and all $d_U^+\to0$
for critical groups incident to $p$. Here $d_U^+=\max(d_U,0)$.
Every limiting sector between compact directions is either a unit
square sector or a corner of a critical triangle of squared sides
$1,5/4,5/4$. For precision, this describes angular and position
limits along a subsequence fixing the finite local combinatorial
data. It does not assert that the limiting assignment coincides
pointwise with a new run at a threshold.

Blocks are eventually absent by their uniform positive residual.
All noncritical groups disappear by their uniform slack, as do
all ungrouped mixed corners and ordinary ungrouped directions by
the strict comparisons above. Critical groups converge to the
stated lengths by strict monotonicity of area on the limiting
critical box. At a circle endpoint an ordinary direction leaves
strict slack. A short direction there tends to length one and
its endpoint angle to $\pi/4$. An active long side can only end
on the circle or at an all-integral short–long corner. A circle
half-angle there must tend to zero. In the short–long case the
long square tends to two and the angular gap tends to $\pi/4$,
the limiting short half-angle. Any such long side therefore
disappears in angular measure, since its radial image is contained
in the vanishing angle subtended by the full chord in the $R$-disk.
The remaining noncritical angular gaps come in pairs of short
half-angles $\pi/4$, including the all-integral short–short
corner above. These give orthogonal unit neighbors. The sectors
kept in full converge in area to their limiting elementary pieces,
and the remaining angular measure tends to zero. The same argument
at $\epsilon=0$ proves the original limiting alternatives, with
no all-integral interior corners needed.
