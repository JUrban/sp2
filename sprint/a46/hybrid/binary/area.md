# Total area of the binary allocation

Use [the definitions and verification conventions](README.md). Write $\beta=D^2-1/\pi>0$. For each site start with a disk of radius $D$. Measure charges as twice the area lost from this baseline divided by $\beta$, allowing negative costs for area gains. There are $2\pi$ angular units available per site. Spending at most this much on average leaves mean area at least $\pi(D^2-\beta)=1$.

## Charges from selected directions

First ignore the losses in negative triples. Let $x$ be a squared length and $r$ the squared endpoint radius of a half-side. Define
$$
 f(x,r)=\arccos\sqrt{\frac{x}{4r}},\qquad
 A(x,r)=\frac{D^2 f(x,r)-\sqrt{x(4r-x)}/4}{\beta}
$$
for $x\le4r$, and set both to zero otherwise. The angle of the half-side sector is $f(x,r)$. Twice the sector's area equals $x\tan f(x,r)/4$. Thus $A$ is the charge for using the triangle in place of its baseline sector.

* For each half of a short side take $A(X,r)$ at the actual endpoint. This is the circle $r=1/2$ or a mixed corner $r=L(X,Y,c)$ with [the squared circumradius formula](multiplicity.md). In either case $r\ge L(1,T,T)=25/64>D^2$.
* For each ordinary compact direction take $J(Y)=A(Y,D^2)$ on each side of its bearing. These are the two halves of the ordinary cap charge at radius $D$. At a critical corner replace this charge on the corresponding half by $A(Y,r)$ at the corner itself.
* Long directions require no charge for the baseline disk.

These charges give an upper bound on the loss. Indeed the short-side and critical sectors are disjoint in angle at each site up to boundaries. In these sectors use the full assigned triangles. The complementary angles extend to radius $D$ unless cut by a compact bisector. Where a short bisector cuts below $D$ outside its own sector, there must be a nearer active bisector, which can only be ordinary compact. Subtracting entire ordinary caps can overcount lost area and so is safe. A critical half-side paid at its actual endpoint contains the entire corresponding angular half-cap since $r>D^2$.

## Mixed corners

The checks in [charge.py](charge.py) use monotonicity of $A$ in its arguments. For $r\ge D^2$ it is nonincreasing in $r$, since the derivative of its numerator with respect to the angle is $D^2-r$. For fixed $r$ it is decreasing in $x$ for $x<2r+2D^2$, by differentiation. This covers $X\le T$ for short sides and the full support of $J$. In particular
$$
 A(X,r)<1.06,\qquad J(Y)<0.288.
$$
A short half-side ending on the circle has $A(X,1/2)\le f(X,1/2)$, with equality only at $X=1$. Indeed twice its triangular area is $\sin(2f)/4\ge f/\pi$ on $[0,\pi/4]$.

Write $\theta=G(X,Y,c)$ for the angle at $p$ of a mixed triangle $p,s,t$, with $s$ short and $t$ the other neighbor.

**Both $Y,c\le C$.** Group all three corners once. They are present by the mixed-corner lemma, and the six half-sides belong to no other group. Reserve the entire corresponding angles at their sites, totaling $\pi$.

For a critical triangle the six triangles make up the whole original triangle, of area at least $1/2$. This follows by increasing the squared sides from $(1,T,T)$ in Heron's formula on the acute range, strictly increasing the area if any side increases. Thus its charge is at most $\pi$. For a noncritical triangle the total charge is
$$
 2\big(A(X,L(X,Y,c))+J(Y)+J(c)\big)<\pi.
$$
This expression decreases weakly in each parameter, by monotonicity of $L$ and the charge functions. It suffices to check $(1.02,T,T)$ and $(1,1.28,T)$ by symmetry, as done in `charge.py`.

**All remaining corners.** Use these strict inequalities with $r=L(X,Y,c)$.
$$
\begin{array}{ll}
 A(X,r)<\theta & Y>C,\\
 A(X,r)+J(Y)<\theta & Y\le C,\ c\ge1.6,\\
 A(X,r)+J(Y)<\theta+0.111 & Y\le C,\ C<c<1.6 .
\end{array}
$$
They remain true if a negative $A$ is replaced by zero since $\theta\ge G(T,2,T)>0.88$. To verify them use the smallest allowed $c$, respectively $T,1.6,C$. On a rectangle use the lower endpoints of $X,Y$ for the charge and the upper ones for the angle. These choices follow from monotonicity, also at closure endpoints. The three tests close on 12, 8 and 13 rectangles.

In the last line transfer $0.111$ of angular cost to $t$, at the opposite end of the compact ordinary edge $pt$, on its side toward $s$. This is allowed because the corner at $t$ is present by the mixed-corner lemma, and the next active direction there on this side is the long direction to $s$. This recipient half-side charge is $J(Y)+0.111<0.399$. There is no ambiguity or duplication because each transfer concerns a particular incident pair of sides at the recipient. The modified charges over all sites have unchanged total.

## Disjoint angular reservations

At each site, arrange active directions in circular order. They are the outward normals to the straight sides of a convex region, so consecutive sides at a corner occur in that order. Divide the circle of directions into gaps between consecutive active normals. A gap either corresponds to a corner or includes the normal directions along an intervening circular arc. With a single straight side take a full turn as the intervening gap.

A grouped corner reserves its whole gap. Elsewhere reserve, beginning at each compact bearing and on the applicable side, a width equal to its charge, replacing negative widths by zero. In the case of an outgoing transfer reduce the short reservation by $0.111$ before clamping. Long directions reserve nothing. The reservations fit disjointly in the following cases.

1. For a mixed corner the inequalities just proved give the claim. An outgoing transfer is used precisely in the third case above. Incoming transfers occur at corners without a short direction.
2. With no short direction, two compact ordinary neighbors have angular separation greater than $2(0.288)$ by $G(C,C,1/2)$. No transfer is received here. For an ordinary compact direction next to a long one the gap exceeds $0.5$ by the rectangle test in `charge.py`. This is enough even with an incoming transfer.
3. At an intervening circular arc each short charge fits within the angle from its normal to its circle endpoint. On the other hand an ordinary compact bearing cannot be closer to that endpoint than $f(C,1/2)>0.5$, since its cap on the circle cannot contain the endpoint in its interior. Thus such gaps fit too, including a gap bounded by two short sides.

This proves disjointness. It remains to pay for negative triples using only the unused angular widths.

## Negative triples

Fix a site $p$. For a negative triple $p,q,r$ put
$$
 x=|pq|^2,\quad y=|pr|^2,\quad a=H(p,q),\quad b=H(p,r),\quad c=H(q,r),\quad \gamma=\angle qpr.
$$
Order $a\le b$. A loss from this triple requires $x,y<C$ and
$$
 \gamma < f(x,D^2)+ f(y,D^2).
$$
Indeed at radius $\sqrt t$ about $p$ the points where $q$ is closer lie in the open arc of half-width $f(x,t)$ centered at its bearing. Both half-widths are below $\pi/2$. When the strict test holds call the smaller angular interval from $q$ to $r$ a block. Its length $\gamma$ is at least $G(x,y,c)$ and exceeds $0.59$, since every negative signature satisfies $|x-y|\le c$ throughout its box and $G(C,C,1/2)>0.59$.

We justify using each block once as a source of angular width. The comparisons are checked in [conflicts.py](conflicts.py), as detailed below.

**Which directions can occur in a block?** No direction of a third site $s$ with $|ps|^2\le C$ and $1/2\le H(p,s)\le T$ can occur in the block, except possibly under all of the following conditions.
$$
 a=1/2,\qquad s\text{ has the binary label of }p,\qquad |ps|^2>1.38.
$$
In fact put $u=|ps|^2$. The test `empty` proves
$$
 G(x,u,H(q,s))+G(y,u,H(r,s))>f(x,D^2)+f(y,D^2)
$$
outside the exception. This contradicts the block test if $s$ is between the bearings. Enumerate the binary label of $s$ using the [triple representatives](README.md), keeping the equal-label case separate. The boxes start at $x=a$, $y=b$, $u=H(p,s)$ and end at $C$, except for the indicated reduction of the upper endpoint of $u$ to $1.38$. Take the rectangle minima on the left and lower arguments $x,y$ on the right, subdividing unresolved boxes.

In particular no third bearing that could itself be a block endpoint lies there. Thus the blocks have disjoint interiors, since intersecting shorter arcs would have a third endpoint in one of them unless both endpoints agree. Distinct potential endpoints cannot share a bearing since their squared mutual separation is at least $1/2$ and their radii belong to $[1/\sqrt2,1.2]$. This bound uses only their labels relative to $p$, as their weights are 4, 5 or 6 and thus they cannot be complementary.

All compact directions are covered by the test. An ordinary compact bearing has distance greater than $0.399$ from each endpoint. Indeed for an endpoint with label bound $i\in\{a,b\}$ the mutual gap square is at least $T-i$ if the compact neighbor has Hamming distance three from $p$, and at least $i$ if it has the label of $p$. The first inequality uses the sum of three Hamming distances at most fourteen. These are the only ordinary compact possibilities. Use $G$ on $[i,C]\times[T,C]$. For a short bearing the corresponding separation exceeds $0.55$ by $G$ on $[i,C]\times[1,T]$ with gap square $i$.

An exceptional bearing in the block belongs to no grouped corner at $p$. It is neither short nor of Hamming distance three. Its two charges total at most $2J(1.38)<0.1$, with no transfer. At most one such bearing occurs in this block. Two would need at least $G(C,C,2)$ between them, since both have parity opposite to $p$. Adding the two endpoint distances of at least $0.399$ already exceeds the maximum block width $f(1/2,D^2)+f(1,D^2)$ for $a=1/2$.

**Grouped corners do not meet the interior of a block.** Each grouped sector has two compact endpoint bearings that cannot occur within the block. The only possible overlap would put the whole block inside the sector. With two ordinary endpoints the sector has width at most $2 f(T,1/2)<0.399+0.59+0.399$. With a short and an ordinary endpoint it has width at most $f(1,1/2)+f(T,1/2)<0.55+0.59+0.399$. The preceding separation estimates exclude both possibilities.

**Remaining width and overlap cost.** No ordinary reservation from outside the block can penetrate it because all such widths are below $0.399$. Short reservations have width at most $1.06$. Therefore their total penetration from the $q$ end is at most
$$
 I(x,a)=\max\left(0,1.06-\min_{1\le X\le T}G(x,X,a)\right).
$$
Indeed every entering interval covers the endpoint and stays within that distance of it. Apply the analogous bound at the $r$ end. Allowing also for the exceptional reservation, there remain at least
$$
 W=\gamma-I(x,a)-I(y,b)-0.1\,\mathbf1_{a=1/2}
$$
angular units inside the block.

For a point at squared distance $t$ lost to this negative triple we have $t\ge5/18$. The three squared pair distances sum to at least $5/2$ by the negative signatures, and to at most $9t$ by the identity relating this sum to the squared distances from the centroid. At radius $\sqrt t$ the angular width of the simultaneous loss is at most
$$
 \max(0,f(x,t)+f(y,t)-\gamma).
$$
This bound also holds when one arc contains the other. Integrating with respect to $t$ gives an upper bound on twice the lost area. It is not necessary that the lost points lie in the directions of the block. The angular widths in the block serve only to bound the charge.

The routine `budget` proves
$$
 \int_{5/18}^{D^2}\max(0,f(x,t)+f(y,t)-\gamma)\,dt<\beta W.
$$
It starts with $[a,C]\times[b,C]$, lower-bounds $\gamma$ by the rectangle minimum of $G(x,y,c)$ and uses rectangle minima for the two angular bounds in $I$. If the block cannot occur, the box is finished. Otherwise use lower endpoints for $x,y$ and an upper Riemann sum over 64 equal steps in $t$, taking right endpoints by monotonicity. Subdivide until the strict comparison holds. All five ordered signatures pass.

Each negative loss is therefore paid for inside a separate block with the width remaining after earlier charges. Summing gives at most $2\pi$ angular units per site on average. This proves the total area assertion, and together with [multiplicity](multiplicity.md) completes the theorem.
