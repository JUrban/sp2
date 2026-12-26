# Why an equality triangle forces its companion

Use the [binary labels and separation bounds](../../a46/hybrid/binary/README.md), $R=1/\sqrt2$, and the coordinates of $A,B,C$ in [the paired area lemma](pair.md). Suppose $ABC$ is an equality triangle in a neighborhood with zero accounting loss. We give precise local hypotheses to avoid assuming a global tiling classification. They will be used in a limit of nearly sharp neighborhoods.

## Hypotheses

The closed pieces at a site $p$ lie within distance $R$, on its own side of every selected bisector. It suffices here to impose the last requirement for Hamming distances 1 to 3, and for identical words of opposite integer parity. The following pieces tile the **angles** about each relevant site, with each piece extending radially to its described boundary.

* A square half-side sector runs from the perpendicular foot of a unit edge to one endpoint of the bisector in the radius-$R$ disk. Its angle is $\pi/4$. The neighbor has the same binary word and opposite parity.
* A triangle sector occupies the angle at $p$ of a triangle of squared sides $1,5/4,5/4$ of the form $ABC$ up to isometry and relabeling. It runs from one edge midpoint via the circumcenter to the next edge midpoint. The circumradius is $5/8$. The unit base joins identical binary words with opposite parity. The apex differs from each of them in exactly three coordinates.

In particular the farthest points in a triangle sector are its circumcenters. Along any angular seam the radial endpoints from the two sectors agree. In fact each ends on one of the selected bisectors or the outer circle, which all pieces respect. It follows that every square half-side sector has another such sector adjoining it on the circle-end ray. Their two unit neighbors are in perpendicular directions, and in the two sectors the coordinates relative to these directions are in $[0,1/2]$. It suffices to have these angular hypotheses at the sites within $R$ of a small neighborhood of
$$
 Z=(0,5/8).
$$
Assume this neighborhood is covered at least twice by closed pieces of distinct sites. We prove that $E,F,G$ of the paired area lemma are present, with their stated words, and form a triangle of the second kind.

## Which sites can cover near the test point?

Since $|C-Z|=3/8$, in a small neighborhood no other site with a selected edge to $C$ can contribute. Such a site has distance at least one to $C$ and is farther from the test point. An identical word of like parity is also excluded by its distance $\sqrt2$ to $C$. Thus we need a site $P$ of Hamming distance $l\ge4$ to $C$. Let $k$ be its distance in bits to the word at $A,B$. Then $k>0$, $k+l\le11$. By reflection take $P=(x,y)$ with $x\ge0$. At the point $Z$, with $t=|Z-P|\le R$, we require
$$
 (x-1/2)^2+y^2\ge 2-k/4,\qquad
 x^2+(y-1)^2\ge 2-l/4 .
$$
Substituting $t^2\le1/2$ gives the useful linear bounds
$$
 \frac{105-16k}{80}+\frac45 x\le y\le\frac{16l-57}{48}.
 \tag{1}
$$
It suffices first to relax by increasing $k,l$ to a pair with sum 11, both at most seven.

* At $(6,5)$ we have $0<y\le23/48$, $x<.46$. Then $(x-1/2)^2+y^2<1/2$.
* At $(5,6)$ we have $5/16+4x/5\le y\le13/16$, $x\le5/8$. Thus $x^2+(y-1)^2\le x^2+(11/16-4x/5)^2<1/2$, by convexity.
* At $(7,4)$ we have $-.0875\le y\le7/48$, $x<.292$. Then $x(1-x)\le y^2$, hence $x\le1.5y^2$. The inequality $x^2+y^2\ge2y$ gives $y\le0$. Thus $x<.012$, $t\ge5/8$, with equality only at $E=(0,0)$.
* At $(4,7)$ we have $0\le x\le R$ and $.5125\le y<1.146$. Also $y\ge\sqrt{1-(x-1/2)^2}\ge\sqrt3/2$. Consequently $x^2\ge1/4-.146^2$ so $x>.47$, and now $y>.97$. If $x\le1/2$, then $y\ge1$ since $y<1$ would give $(1-y)^2\le(1/2-x)^4<1/4-x^2$ when $x<1/2$, and is impossible also at $x=1/2$. Thus $t^2\ge1/4+(3/8)^2$, by expanding about $C$. For $x>1/2$ use $y\ge1-(x-1/2)^2$ to obtain $t^2>(5/8)^2$ directly. Equality is possible only at $(1/2,1)$ or its reflection.

Equality in the last two alternatives requires the indicated original Hamming distances, by the distance to the closer base vertex and to $C$.

## Ruling out a square sector

In the $(7,4)$ alternative the vector $Z-P$ is within $2^\circ$ of vertical upward since $x<.012$, $y\le0$. A square half-side would have a unit neighbor $P+e$ in a direction making at most $45^\circ$ with $Z-P$. But $C-P$ also makes at most $2^\circ$ with vertical, and
$$
 e\cdot(C-P)\ge |C-P|\cos(49^\circ)>|C-P|^2/2,
$$
since $|C-P|<1.09$. This places $P+e$ below unit distance from $C$, contrary to $l\le4$.

In the $(4,7)$ alternative the vector $Z-P$ points at an angle between $25^\circ$ and $49^\circ$ below negative horizontal, by $x\in(.47,R]$ and $y\in(.97,1.146)$. If in a square sector, $Z-P$ lies between two perpendicular unit directions with both projections in $[0,1/2]$. As $t\ge5/8$, its angle to each is in $[36^\circ,54^\circ]$. The more downward direction $e$ thus lies within $29^\circ$ of vertical down. It gives
$$
 |P+e-B|^2\le(.208+.5)^2+(1.146-.86)^2<1 ,
$$
contradicting $k\le4$. The elementary angle bounds have slack. For example $\tan25^\circ<.47$, $\tan49^\circ>1.14$, $\cos36^\circ>.80$ and $\cos49^\circ>.65$ follow by the alternating Taylor bounds through degrees six and seven for cosine and sine.

## Forcing the other three sites

Take points $(0,5/8-\delta)$ with $\delta\downarrow0$. At each take a covering site different from $C$. By local finiteness we can fix one site and piece on a subsequence. It covers $Z$ in the limit. The square cases just excluded leave only triangle sectors. These have radius at most $5/8$. The two possibilities $(\pm1/2,1)$ at equality have distance **greater** than $5/8$ from every point of the sequence. Therefore $P=E$ with the complementary word to $A$. At $Z$ we see the circumcenter of an equality triangle at $E$. The site $E$ cannot be a base vertex since then its unit neighbor would be at angle $\arccos(.8)$ to $Z-E$, excluded by the first square-sector argument. As apex, it forces the base to be $F,G=(\pm1/2,1)$. Their distance $1/2$ to $C$ forces their words to be the complement of the word at $C$. This proves the claimed pairing. Only a fixed bounded neighborhood of the original triangle was used.
