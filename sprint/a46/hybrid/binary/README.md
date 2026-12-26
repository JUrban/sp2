# A proposed twofold allocation for binary shifts

Work over the plane with full $D_7$ layers at separation $\sqrt2$ and shifts in a common coset of $\tfrac12\mathbb Z^7$. Their binary labels are twice the shift differences relative to a fixed origin, modulo two. For Hamming distance $k>0$ the lower bound on squared projected distance is $H=2-k/4$. For equal labels put $H=1$. At equal labels the shifts differ by an integer vector, so a projected gap below $\sqrt2$ forces odd parity. In particular two such same-label neighbors of a common site are spaced by at least $\sqrt2$.

Put $R=1/\sqrt2$, $D=3/5$, $\beta=D^2-1/\pi$. Call pairs with $k\le3$ selected. For any finite set use $V_p$ from the [mixed proof](../../../a07/mixed.md), the radius-$R$ disk cut by selected bisectors. Only neighbors at distance below $\sqrt2$ matter. Call a selected direction compact if its squared length $X\le 4D^2=1.44$, short if $X<5/4$, and long if $X>1.44$. A short neighbor necessarily has the same binary label. All compact bisectors have active sides containing their midpoints in relative interior, since every mutual selected-neighbor squared separation is at least $1/2$ whereas $1.44-1<1/2$. This uses the Hamming triangle inequality. Short sides never meet each other inside the disk.

An interior corner between a short neighbor $s$ and another selected neighbor $t$ forms an acute mixed triangle, with $X=|ps|^2<5/4$, $Y=|pt|^2,c=|st|^2\ge5/4$ since $t$ has the same nonzero Hamming distance at most three to $s,p$. When $Y,c<7/4$ the [mixed proof](../../../a07/mixed.md) gives the same corner at all three sites, with no extra selected ties. Call such a triangle critical if $X\le1.02$ and $Y,c\le1.28$.

## Allocation

In $V_p$ keep all points at radius at most $D$, except where there are two closer sites $q,r$ such that $pq,pr,qr$ are all unselected. Call this a negative triple. Also keep points of $V_p$ outside this radius in either of the following areas.

* The sectors from $p$ to its short sides.
* The corner sectors of a critical mixed triangle, from either of the two incident side midpoints to the corner, at each of its three vertices.

The verification will show multiplicity at most two and total area at least the number of sites. This would give sharp upper number density one.

## Proof structure under verification

For multiplicity any triple of retained sites at $z$ is negative. At least one radius exceeds $D$. For any such site on a short-side sector or a critical corner incident to a short side there is an integral companion $s$, at radius between the site's distance and $\sqrt{1.25(1-\sqrt2 d)+d^2}$ or $0.715$ respectively, with angle at $z$ at least $90$ degrees. One, two and three such companions are excluded by lower angular sums. A large-radius critical apex has two nearby equal-label companions at radius at most $0.715$, and itself has radius at most $0.633$. This too precludes a negative triple.

For area compare twice the cost lost from a baseline disk of radius $D$ divided by $\beta$. Budget $2\pi$ per site. An ordinary compact direction of square $Y\ge1.25$ costs on each side $r(Y)=(D^2 f-Y\tan(f)/4)/\beta$ with $f=\arccos(\sqrt Y/(2D))$. A short half-side ending at angle $a$ costs $A=(D^2a-X\tan(a)/4)/\beta$ with $a$ measured from the side normal. At a circle endpoint $A\le a$. The charge is at most 1.06 always and at most the angle to its adjacent direction when that direction is long. For a mixed neighbor compact and opposite square $c\ge1.6$, $A+r(Y)$ fits the angle at $p$.

Group all mixed triangles with $Y,c\le1.44$ and pay from the three full angles. The summed retained area across the sectors is at least $1/2$, using the full triangle area in the critical range, otherwise clipping the four half-sides of $Y,c$ at $D$. When $Y\le1.44<c<1.6$, pay the short-compact angle at $p$ by its actual width and reserve an extra $0.111$ radians at the opposite end $t$ of the compact ordinary side, on the side toward the long neighbor. This fits because $A+r(Y)$ exceeds the angle by at most $0.111$. The other two corners pay normally.

All charges are thus reserved inside disjoint angular intervals between consecutive compact directions. All ordinary one-sided reservations are at most $0.399$ and short reservations at most $1.06$. Critical grouped angles use the entire sector once. Compact directions are active, so long directions at actual mixed corners occur in the right order. Two compact ordinary directions have angular distance at least $0.598$ and a long direction entering between them gives at least $0.5$ on each side.

Finally negative overlaps come in angular blocks between $q,r$ at distances below $2D$. Such a block contains no other negative-neighbor bearing and no compact bearing. Therefore blocks have disjoint interiors and can intersect only the short reservations extending in from the two ends. There is enough room left after these possible incursions to pay their overlap charge.
