# Redistributing angular charges within a cluster

Use [the notation](README.md) with $\beta=d-1/\pi$. The baseline at each site is the radius-$D$ disk and charges are twice area lost divided by $\beta$. Keep the same functions as in [the earlier cluster proof](../clusters/area.md),
$$
 f(X,r)=\arccos\sqrt{X/(4r)},\qquad
 A(X,r)=\frac{d f(X,r)-\sqrt{X(4r-X)}/4}{\beta},\qquad J(X)=A(X,d),
$$
with $f,A$ zero when $X>4r$. The total budget is $2\pi$ per site. It suffices to fit all angular charges after allowed transfers between sites.

For each short half-side $X<T$ ending at squared radius $r$, charge
$$
 \max(0,A(X,\min(r,r_X))).
$$
Indeed when $r>r_X$, the sector from the perpendicular foot up to angle $f(X,r_X)$ is kept in full before the negative exclusions, and the rest of the angle out to $f(X,r)$ is kept up to squared radius $r_X>d$. Ignoring this extra gain is safe. For an ordinary compact direction $T\le X\le C$ charge $J(X)$ on each half, and zero on longer directions. This upper-bounds all loss before the negative exclusions by [the cap argument](../../hybrid/binary/area.md#charges-from-selected-directions). In particular a short bisector cannot cut the baseline disk in a direction outside its own side sectors unless another active bisector cuts at least as much.

We assign these charges among disjoint intervals beginning on the appropriate side of each compact bearing. Set $E=1.38$. Each resulting width is at most $0.97$, and any with $X>E$ is below $0.05$. Our transfers will only change widths for $X\le E$.

## Bounds for a half-side

Every interior corner comes from a triangle in the cluster and cannot have a fourth competitor from that cluster in its closed circumdisk. Four points of mutual distances at least one cannot fit inside a disk of radius strictly below $R$. Their angular separations at its center would all exceed $\pi/2$. Consequently all three corners match, with no ambiguity, as all three vertices use the same competitors. The triangle is acute since all three squares lie in $[1,2)$. The squared circumradius $r$ is at least $4/9$ by the centroid identity applied to condition 1. Circle endpoints have squared radius $1/2$.

Let $X=1+a$. We use the following bounds, with the numerical comparisons verified in [check.py](check.py).

* For $0\le a\le0.13$, $A(X,r_X)\le\pi/4-a$. Indeed $A(1,1/2)=\pi/4$, and the negative derivative along the cutoff curve is
$$
 \frac{2d+2r_X-X-(9/5)X(r_X-d)/r_X}{4\beta\sqrt{X(4r_X-X)}}.
$$
The test `cap_rate` bounds the numerator strictly above $4\beta$ by interval subdivision. The square root is at most $2r_X\le1$.
* For $T\le X\le E$, $J(X)\le\pi/4-a$ as well. This follows at the two endpoints by direct evaluation and between them by convexity, since $J'(X)=-\sqrt{(4d-X)/X}/(4\beta)$.
* For $1\le X\le T$ and $4/9\le r\le1/2$ the derivative formulas of [the earlier proof](../clusters/area.md#interior-triangles) give
$$
 -\partial_X A>2.8,\qquad -\partial_r A(1,r)\le(1/2-d)/\beta<3.4 .
$$
Thus if $r\ge1/2-v/4$ the untruncated charge is at most $\pi/4+0.85v-2.8a$. Also $A(X,r)\le A(1,4/9)<0.953$, improving to $0.92$ when $X\ge1.01$.

In particular short charges always lie below $0.953$ and ordinary ones below $J(T)+0.0001<0.619$. We use the strict $J(T)<0.618$ below. At a circle endpoint a short charge fits within $f(X,1/2)$ because $\pi/4-a\le f(1+a,1/2)$ on this range by differentiation. An ordinary charge fits too. Split at $X=1.2$ and use $f(1.2,1/2)>J(T)$ and $f(C,1/2)>J(1.2)$. This accounts for all gaps involving a circular arc.

## Interior triangle cases

Order the three squares as $X\le Y\le Z$. The angle between the normals of two incident sides at a vertex equals the angle of the triangle there. The three angular gaps sum to $\pi$.

**All compact.** Since $X+Y+Z\ge4$ and $Z\le C$, we have $X\ge1.12$, $Y\ge1.28$. For $X\ge T$ the two largest incident charges sum to at most $J(T)+J(1.28)<0.84$. For $X<T$ we have $Y\ge1.43$, and the short charge is below $0.67$ by the cutoff and derivative bounds above, while $J(1.43)<0.01$. All angles are at least $G(C,C,1)>0.84$, so no transfer is necessary.

**At most one compact.** Any ordinary charge fits since $G(C,2,1)>0.618$. Any short charge fits since both angles adjacent to that edge are at least $G(T,2,C)>0.97$.

**Two compact and $Y>E$.** Here $Z>C$. The half-charge for $Y$ is $J(Y)<0.05$. At the common vertex with $X$, both charges fit. For $X$ short use $G(T,C,C)>1.1$, otherwise $G(C,C,1)>0.84$. At the two other vertices any ordinary charge fits by $G(C,2,1)>0.618$. For a short $X$ incident to $Z$ split at $X=1.01$. The corresponding angle is at least $G(1.01,2,E)>0.953$ or $G(T,2,E)>0.92$ respectively. This also covers a truncated short charge, which is at most $\pi/4$.

**Two compact and $Y\le E$.** Let $a=X-1,b=Y-1,v=a+b$. By the triangle sum condition $r\ge Z/4\ge1/2-v/4$. Each charge on $X$ is at most
$$
 \pi/4+\max(-a,\,0.85v-2.8a),
$$
and similarly on $Y$. This bound is positive throughout the range. The sum of both is at most $\pi/2$. In fact the sums of the two correction terms, considering either entry of each maximum, are at most $-v$, $-0.15v$ or $-1.10v$. Thus the four charges total at most $\pi$.

At the common vertex of $X,Y$ we can reserve its entire angular gap, starting from the two compact bearings, since the angle is below $\pi/2<2(0.97)$. At the other two vertices we can reserve up to their angles capped at $0.97$, starting from the single compact bearing. If no cap is active this suffices. If an angle adjacent to $Z$ exceeds $0.97$, its opposite squared side exceeds $1.2$. Indeed otherwise its cosine is at least $1-1.2/(4-1.2)=4/7$ by $X+Y+Z\ge4$ and the arithmetic-geometric mean inequality. The four charges now total at most
$$
 2(0.953+J(1.2))<\pi-2(1.15-0.97),
$$
which fits since each angle adjacent to $Z$ is below $G(1,C,E)<1.15$. Redistribute the four charges arbitrarily within these capacities. Each occurrence of a half-side at a corner belongs to only one triangle, so the transfers do not conflict. The bound by $0.97$ applies to the actual reserved interval from each bearing, even when the angular gap itself is larger.

## Negative blocks

Use the [earlier cluster block proof](../clusters/area.md#paying-for-negative-blocks) with the new constants. For a block of $p,q,r$ write $x,y$ for the squared lengths to the endpoints $q,r$, and $c=h_{qr}$. Any other compact direction or possible endpoint at $p$ has squared length $u\in[1/2,C]$. Use lower gap bounds $l,m\in[1/2,1]$ to $q,r$, with $l+m\ge3/2$ as before.

* When $u\le E$, `empty` excludes the bearing from the block by the same strict inequality as before.
* If $u>E$ and the site is a possible endpoint, $x+l,y+m\ge3/2$. Indeed either the corresponding two endpoints lie in the same cluster, giving lower bound one between them, or one uses the negative triple with $p$. The test `far` takes these extra bounds into account by using the upper endpoints of $x,y$ in the two subtractions. This excludes every other possible endpoint and proves disjointness of the block interiors.
* Any remaining compact bearing in the block has $u>E$ and pays less than $0.1$ total. At most one can occur, since the angular gap of two such bearings is at least $G(C,C,1)$, and each distance to a block endpoint is at least the rectangle minimum of $G$ on $[1/2,C]\times[E,C]$ with lower squared gap $1/2$. The sum of these three angular bounds exceeds $2 f(1/2,d)$. The rectangle minimum also exceeds $0.05$, so such a direction outside the block cannot penetrate it.

Every other penetration from the $q$ end is bounded in total by
$$
 I(x,c)=\max\!\left(0,0.97-\min_{1\le X\le E}G(x,X,3/2-c)\right),
$$
since $q,r$ and the penetrating neighbor form a negative triple. The remaining width is at least $\gamma-I(x,c)-I(y,c)-0.1$ where $\gamma$ is the block angle. The test `budget` verifies the same upper integral bound as in the earlier proof using this reduced width on every block. The cutoff $5/18$ still holds by the negative triangle sum. Thus the costs of all negative exclusions fit after the redistributed reservations. Summing the charges over the sites proves total area at least $|F|$.
