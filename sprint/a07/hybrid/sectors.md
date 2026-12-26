# The half-grid sector estimate

Take the full [gap-dependent selection](../../a46/extended.md) and [hybrid rule](README.md) with common-lattice half-grid shifts as in [the short-disk lemma](empty.md). Work at a site $p$. As there, a neighbor's type $i$ for nonintegral difference means Hamming distance $8-i$ from $p$, with lower bound $h_i=i/4$ on the planar squared distance. At distance strictly below $\sqrt2$, all integral neighbors have the same shift modulo $D_7$, opposite to $p$, and pairwise squared gap at least two. Such a neighbor has squared gap at least $h_i$ to any nonintegral neighbor of type $i$.

Use **squares** for all radial variables throughout this proof. Set
$$
 T=25/64,\quad M=4T,\quad \beta=T-1/\pi,
 \qquad f_x(t)=\arccos\min(1,\sqrt{x/(4t)}).
$$
A neighbor at square $x$ beats $p$ on the circle at square $t$ in an open arc about its bearing of half-width $f_x(t)$. Put
$$
 C(x)=\int_0^T f_x(t)\,dt=T f_x(T)-\sqrt{x(4T-x)}/4
$$
for $x\le M$ and zero otherwise. The function is nonincreasing.

Use all integral neighbors with square $s\le 3/2$ as anchors. If none exist [the short-disk lemma](empty.md) applies. Otherwise split the circle at their bearings. Fix one sector, with anchors of squares $s,s'$ at angles $0,\omega$, allowing the full turn for one anchor. Our goal is retained area at least $\omega/(2\pi)$. Up to square $T$, twice the area we may lose is $\beta\omega$. Anchor masks cost $C(s)+C(s')$ in these units.

## Sites in the sector

For any point off the anchor masks at square at most $1/2$, a site beating $p$ with bearing outside the sector must have type 1 or 2. Indeed lift the bearing to within $\pi/2$ of the point's direction. If negative, use coordinates relative to the left anchor $a=(\sqrt s,0)$ and $p=0$. The point $z$ has $z_1\le\sqrt s/2$, $z_2\ge0$, with both the outside site $q$ and $z$ lying on the positive side of the vertical axis. Then
$$
 |q|^2<2q\cdot z\le q\cdot a
$$
so $q$ lies inside the disk of diameter $pa$. One of its squared distances to the endpoints is strictly below $s/2\le3/4$. The other end of the sector is symmetric. This argument also excludes other anchors from further cutting the area under consideration.

Through square $T$, only sites of squared radius below $M$ matter. Excluding anchors, classify them as follows.

* $A$ consists of unselected sites at $p$ of type 1 or 2.
* $B$ consists of unselected sites at $p$ of type 3, 4 or 5. For type 5 the squared radius must be below $3/2$.
* $S$ consists of the remaining selected sites, with squared radii in $[3/2,M]$. These are integral, type 5 at square at least $3/2$, or type 6.

These follow by substitution into the cutoff. The rounding sum is half the Hamming distance. Use $c(i,j)$ for the squared gap lower bound from [the short-disk lemma](empty.md), with inputs $h_i,h_j$ in its formula for $c_0$. An unselected pair of sites nearer than $p$ must have Hamming distance at least three. In particular it cannot be two members of $A$, and involves some $B$. The three pairwise squared distances in any triple sum to at least $5/2$ here by the Hamming formula (for a conflict both differences at $p$ and the remaining difference are nonintegral). Since the sum is at most nine times the enclosing squared radius by the centroid identity, conflicts cost nothing at $t<5/18$.

## Ordered charges for two or more B sites

Suppose at least two $B$ bearings are in the sector. Use them all in order, inserting all interior $A$ bearings between the first and last $B$. The resulting list has length $m\ge2$. The exterior $A$ bearings and all other $A$ bearings before or after this list are treated at the ends. For wrapped sectors we can always include lifts on both sides when needed. Gaps between consecutive list entries are called internal. There are also two end gaps running to the anchors.

An $S$ bearing belongs to one of these gaps, with either choice on a tie. Deduct $2C(3/2)$ from that gap's allowance for each such site, covering its full mask. Optionally **promote** the first list entry if of type 5 immediately followed by type 4, or the last in the reflected situation. For each promoted entry at square $x$ remove its entire mask, deducting $C(x)$ from each incident gap. These operations only decrease the retained area under study.

For list entry $j$ at bearing $b_j$ use signed width $w_j=f_{x_j}(t)$, negated if promoted. On an internal gap $u=b_{j+1}-b_j$, charge the width
$$
 [w_j+w_{j+1}-u]_+, \qquad [a]_+=\max(a,0).
$$
On the left end gap $\theta=b_1$ let $P$ bound $f_y(t)-(b_1-b)$ for every beating $A$ of square $y$ and bearing $b$ preceding the list. Charge
$$
 [P+\min(w_1,\theta-f_s(t))]_+.
$$
Do the same at the other end. Integrate all width charges over $t\in[5/18,T]$ for deductions from twice the area.

To see sufficiency, any remaining conflict has two beating sites with at least one in the list. On their ordered sublist including those endpoints, a test direction $d$ lies to the left of the right boundary of the first shadow and to the right of the left boundary of the last. Thus for some consecutive pair $j,j+1$ it lies in
$$
 b_{j+1}-w_{j+1}\le d\le b_j+w_j.
$$
Indeed, failure at a step gives $d<b_{j+1}-w_{j+1}$, hence $d\le b_{j+1}+w_{j+1}$, using exclusion of promoted masks for negative widths. Inactive widths are zero and cause no problem. For an outside endpoint adjoin just that endpoint to the list and apply the same proof. All intervals arising from such endpoints on the left start at the same $b_1-w_1$, have right endpoints bounded by $b_1+P$, and can be clipped at $f_s(t)$ from the left. This proves the end formula. Reflected intervals work identically.

Write $E_{ij}$ for $\beta u$ minus the internal gap deductions, including any $S$ and promotion costs. Write $F_i$ for $\beta\theta$ minus the end deductions, including $C(s)$ for the anchor. Use these symbols without superscript for the unpromoted case. We will need their sum over the sector to be nonnegative.

## Estimates and assembly

The following numbers are in **thousandths** of twice the area. Their [verification](sector-checks.md) is by scalar inequalities with directed arithmetic.

1. Every unpromoted internal gap has $E\ge0.8$. All have $E\ge25$ except $11,35,44,45$ (in either order), for which the bounds are respectively $20,18,15,0.8$. Also $E_{55}\ge31$. The bound for $35$ rises to 25 if the type 3 square is at least $15/16$.
2. The end bounds are $F_3\ge-9.5$, $F_4\ge-2.4$, $F_5\ge-15.1$. The first rises to zero for square at most $15/16$. An end containing any $S$ has $F\ge5$.
3. At an end of type 4, $F_4+E_{45}\ge1.1$. At an end of type 5 followed by type 4, put $Q=F_5+E_{54}$ taking the better of the unpromoted and promoted choices. Then $Q\ge0.55$ except in the tight range specified below, and always $Q\ge-0.50$. Also $Q+F_4\ge0$ for a list of just these two sites.
4. The only possible exception to $Q\ge0.55$ has no $S$ in the two gaps concerned, and the 5 and 4 labels are complementary. The squares $X,Y$ of the 5 and 4 satisfy $X\le1.27$, $Y\le1.18$. In this case with actual internal angle $u$,
$$
 Q/1000\ \ge\ \beta(u-u_0)+0.06(X-5/4),\qquad u_0=\arccos(2/\sqrt5)
$$
where $Q/1000$ means converting back to the original units. The [tight calculation](sector-checks.md) uses slightly more precise restrictions for this estimate.

For two entries both are $B$, and the listed inequalities give the claim directly (for $35$ split at $15/16$). For three or more, pair each end with its first internal gap. The two promotion choices do not interfere. An end of shape $54$ gives at least $-0.50$ and every other end gives at least $1.1$. If both ends are $54$ and $m\ge5$, there remain at least two gaps worth $0.8$ each. For $m=4$ the remaining gap is $44$, worth at least $15$.

This leaves $545$ with two tight ends. Both outer labels are complementary to the middle one and thus equal to each other. Their squared distance is at least one. With $X,X'$ their squares, the two internal angles sum to at least
$$
 G(X,X',1)=\arccos\frac{X+X'-1}{2\sqrt{XX'}}
 \ge 2u_0-0.3(X+X'-5/2)
$$
by differentiation on $[1.25,1.27]^2$. The two tight inequalities now sum to a nonnegative amount since $0.3\beta<0.06$.

Thus every sector containing at least two $B$ sites already meets the target using radius $5/8$.
