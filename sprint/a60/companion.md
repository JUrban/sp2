# Quantitative forcing of a complementary triangle

Use the constants and measure of [the effective theorem](effective.md). Every critical triangle with base midpoint $o$ and
$$
 \mu(B(o,2))<\eta=10^{-18}
 \tag{C}
$$
has a match. This argument also applies if its own surplus is nonnegative.

## Geometry at a site with small mass

For every site $p$ in this disk, $g_p<\eta$ and $e_p^0<100\eta$. Thus there are no negative blocks there, no noncritical groups and no ungrouped interior corners except meetings of two short sides. This uses the spare angular widths in [the checks](effective.md#1-angular-checks), including after transfers or clamping. An ordinary direction cannot end on the circle. The total of the angular lengths of all circular arcs and unreserved long half-angles at such arcs is at most $100\eta$. Every short side ending on the circle has squared length at most $1+100\eta$ for its defining edge. At an interior meeting of short sides both incident squares are at most $1+32e$, and the squared endpoint radius is within $64e^2$ of $1/2$.

Consequently any ray retained above $D$ outside a critical sector goes through the half-side of a short neighbor. On this side of that neighbor there is a second short neighbor. Their defining edges have lengths in $[1,1+10^{-10}]$, angular separation within $10^{-10}$ radians of $\pi/2$ and the ray lies between them. To see this, at an interior meeting their gap is the sum of the two $f$ values. If the short side reaches the circle, follow the arc, ignoring any intervening long sides. These long sides must have both endpoints on the circle, since all other remaining corners are grouped critical corners or short-short meetings. The next compact side is short, since ordinary circle endpoints are excluded. The gap between the two short normals is the sum of their circle half-angles plus intervening arc and long half-angle lengths. This also applies if a circular arc has zero length. The sum is within $10^{-10}$ of $\pi/2$, using $|f_x|<1$, $|f_r|<2$ near $1\le x\le1.001$, $.499\le r\le.5$. Hence the next short normal is distinct even if one had allowed for a full turn. Both cuts hold on the ray up to the point retained.

Put $b=10^{-12}$. All squared sides of any critical group incident to $p$ differ by less than $b$ from the reference values $1,T,T$. Indeed an unmatched group has $d_K<3\eta$, so (1) of the effective proof bounds the excess and each leg square is at least $T-e^2$. A matched group has $t<12000\eta$ by its payment into $g_p$, and each squared length differs by at most $5t$. In particular its circumradius is within $10^{-11}$ of $5/8$, by $L(X,Y,c)=XYc/(4XY-(X+Y-c)^2)$. The numerator differs from $25/16$ by at most $5b$ and denominator from four by at most $16b$. Every critical sector has radius at most this circumradius by convexity.

## The second site

Write $ABC$ for the given critical triangle and normalize it as in [the six-site estimate](six.md). Denote its reference positions by
$$
 A_0=(-1/2,0),\quad B_0=(1/2,0),\quad C_0=(0,1).
$$
All three actual sites are inside $B(o,2)$, so have positional errors at most $3b$. Indeed the base deviation is at most $b$ and the apex coordinates satisfy $|x_C|\le b$ by subtraction of the two squared legs, $|y_C^2-1|\le2b$ by averaging them.

Put $Z=(0,5/8)$, $d=10^{-8}$ and $r=d/10$. The disk of radius $r$ about $Z-(0,d)$ lies in $B(o,2)$ and in the disk of $C$. Its area $\pi r^2$ exceeds $\eta$, so by (C) it contains an off-boundary point $v$ covered twice by the retained pieces. Choose a covering site $P\ne C$. Now $|v-C|<.376$, $|v-P|\le R$ and $P$ lies inside $B(o,2)$. The pair $PC$ is a link. Its Hamming distance $l$ is at least four, since a selected edge would imply either $|P-C|>1.4$ for a diagonal or a violated cut, using $|P-C|\ge1$ and $2|v-C|<1$. The Hamming distance $k$ from $P$ to the base word is positive, with $k+l\le11$ because the base and apex words differ in three places.

By reflection take $P=(x,y)$ with $x\ge0$. Put $a=10^{-9}$. We have
$$
 (x-1/2)^2+y^2\ge 2-k/4-a,\qquad
 x^2+(y-1)^2\ge 2-l/4-a,\qquad
 |P-Z|^2\le1/2+2d .
$$
Here $a$ covers both the local Hamming error $z_0$ and displacement to the reference positions. These comparisons use a local chart through the link $PC$ and the original triangle. They also hold, with the appropriate words, for comparisons of a short neighbor of $P$ to $B_0,C_0$, since it is linked to $P$. Substitution gives
$$
 (105-16k)/80+4x/5-10^{-7}\le y\le (16l-57)/48+10^{-7}.
$$
Increase $k,l$ if needed so that $k+l=11$, retaining $k,l\le7$. We label the following cases by these relaxed values.

* $(6,5)$ gives $0<y<.48$, $x<.46$, contradicting the first distance inequality.
* $(5,6)$ gives $.312+.8x\le y<.813$, $x<.626$. Then $x^2+(y-1)^2\le x^2+(.688-.8x)^2<.49$ by checking both endpoints, a contradiction.
* $(7,4)$ gives $-.088<y<.146$, $x<.292$. Then $x(1-x)\le y^2+a$, so $x\le1.5(y^2+a)$ and $x^2\le .1y^2+5a^2$. From $x^2+y^2\ge2y-a$ we obtain $y\le2a$. Thus $x<.012$ and $.625-2d<|P-v|$.
* $(4,7)$ gives $x<.708$ and $.512<y<1.146$. The first distance comparison gives $y\ge\sqrt{.75-a}>.866$, then the second gives $x>.47$, and now $y>.97$. In this case
$$
 |P-Z|^2\ge25/64-3a.
$$
Indeed, for $y\ge1$ expand about $C_0$. For $y<1$, write $q=x-1/2$, so $y\ge1-q^2-a$. If $q\ge0$, direct expansion of $(1/2+q)^2+(y-5/8)^2$ gives the bound. If $q<0$, then $|q|<.03$ and the comparison to $C_0$ yields $|q|\le q^2+(q^2+a)^2+a\le.04|q|+2a$. Hence $|q|\le3a$ and $y\ge1-2a$, so expansion about $C_0$ again suffices. Since $|P-Z|<.708$ and $y>.97$, the downward shift of the test disk gives
$$
 |P-v|^2\ge |P-Z|^2+2d(y-.625)-2r(.708+d)
 >25/64-3a+.5d .
$$

## Excluding all but the companion apex

Both remaining alternatives have $|P-v|>D$. In $(4,7)$ the last bound puts $v$ beyond any critical sector of $P$. It must lie between the two short neighbors described above. The angle to each neighbor is at least $36.5^\circ$ because the projection along its unit vector is at most $(1+10^{-10})/2$ by the cut, while $|P-v|\ge5/8$. Thus both angles are between $36^\circ$ and $54^\circ$. The direction of $v-P$ lies from $25^\circ$ to $49^\circ$ below leftward horizontal using $x\in(.47,.708)$, $y\in(.97,1.146)$. The more downward neighbor $P'$ therefore has direction within $29^\circ$ of vertical down. It satisfies
$$
 |P'-B_0|^2\le (.208+.501)^2+(1.146-.86)^2<1-a.
$$
This contradicts the actual $k\le4$, since its word is that of $P$.

In $(7,4)$ both $v-P$ and $C-P$ are within $2^\circ$ of vertical up and $.99<|C-P|<1.09$. If $P$ covers $v$ via a short half-side, the short neighbor makes angle at most $45^\circ$ with $v-P$. The same holds for the unit-like base neighbor if $P$ is the base end of a critical sector covering $v$. Indeed at a base end the whole corner angle has cosine within $10^{-10}$ of $1/\sqrt5$ by the cosine rule, while the angle from the ray to the other leg has cosine at most $\sqrt{T+b}/(2(.625-2d))$ by the cut. The difference of these angles is below $45^\circ$. In either case this neighbor $P'$ has
$$
 |P'-C|^2\le 1.09^2+(1+10^{-10})^2-2(.99)\cos(49^\circ)<1-z_0,
$$
impossible since $l=4$.

Thus $P$ is the apex of a critical triangle and $|P-v|\le5/8+10^{-11}$. It follows that $y\ge-1.2d$, $x\le2a$ and $|P|\le1.3d$. In particular the actual $k=7$. The direction $v-P$ differs from vertical by at most $10^{-8}$ radians. Let $u=\arctan(1/2)$. The angles to the two legs are each at least $u-10^{-6}$ by the cut bound $\sqrt{T+b}/(2(.625-2d))$ on their cosines. Their sum differs from $2u$ by at most $10^{-9}$ by the cosine rule, so each differs from $u$ by at most $2\cdot10^{-6}$. The two base vertices are therefore within $3\cdot10^{-6}$ of $(\pm1/2,1)$, since their leg lengths differ from $\sqrt T$ by at most $b$. Their distances to $C$ are below $.501$, forcing the complementary word to $C$ by the separation inequalities.

These are precisely the six sites and labels of [the paired comparison](six.md). All are connected by links inside their union. In the reverse normalization the extra translation has length at most $3\cdot10^{-6}$ and the angular correction after reversing the vertical axis is at most $10^{-5}$ radians, since the base vector differs from a horizontal unit vector by at most $6\cdot10^{-6}$. Both normalizations have errors below $10^{-4}$ including the relative shift errors, bounded by $5e$ via the links. Thus the original triangle has a match. The elementary trigonometric bounds in this proof are checked in [robust.py](robust.py).
