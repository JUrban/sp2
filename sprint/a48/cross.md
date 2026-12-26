# Explicit five-dimensional density bound with three arbitrary omissions

Use the 40 roots $R=\{\pm e_i\pm e_j:i<j\}$, lattice $D_5=\mathbb Z R$ and minimum separation $\sqrt2$. A **small triple** is the image of
$$
 D=\{e_1+e_2,e_1+e_3,e_2+e_3\}
$$
by a signed permutation. Equivalently its root graph closed neighborhood has size 21. For the latter characterization see [the check](cross.py). The characterization also shows that this condition is invariant under all automorphisms of the root system.

**Theorem.** A packing $Y$ has upper number density at most $1/2$ if a nonempty subset $A$ of its sites has the following property. At each $p\in A$ there is an orthogonal frame $U_p$ in which all but at most three root labels $r$ have selected neighbors $p_r\in A$ with
$$
 \|p_r-p-U_p r\|\le\eta=10^{-80}.
$$
Periodic equality forces $D_5$ up to isometry. The [average error conclusion](../a11/average.md) holds with $c=10^{-18}$.

The [general extension theorem](../a11/extension.md) permits four arbitrary omissions at some positive tolerance. This result gives a numerical tolerance with three omissions and includes the case arising from [defect-degree propagation](propagate.md).

## 1. Quantitative alignment

At a site with one of these stars, in its coordinates consider other packing sites $y$ at distance at most $\sqrt2+2\eta$. At most one lies farther than $10^5\eta$ from **every** ideal root.

To prove this only unselected sites need consideration. By separation, $w=y/(1+5\eta)$ pairs at most one with each selected ideal root, and $\|w\|^2\ge2-20\eta$. Indeed $\|y-r\|\ge\sqrt2-\eta$ at each selected ideal root $r$, giving $\langle y,r\rangle\le1+3\sqrt2\eta+2\eta^2<1+5\eta$. Sort the signed coordinates of $w$ to be $a\ge b\ge c\ge d\ge e\ge0$. At most three roots have pairing above one, so $a+e\le1$. If $b+c\le1$ as well, the [chamber check](cross.py) shows that the polytope given by this ordering and these two inequalities has all vertices of squared norm at most $7/4$ except $(1,1,0,0,0)$. Hence the weight away from that vertex is at most $80\eta$ by convexity. The diameter bound $2\sqrt2$ and rescaling give distance at most $500\eta$ from $y$ to a root. Otherwise $b+c>1$, so the three violated labels are exactly $D$ in the display above. In particular a site whose omissions do not form a small triple has **no** exceptional near contacts.

Write $H=(1,1,1,0,0)$ and $V$ for the four points $(1,1,1,\pm1,\pm1)/2$. Then $w$ is a convex combination of $D, H, V$. Indeed with $m=\max(|w_4|,|w_5|)$ and $u_i=1-w_i$ for $i\le3$, one has $u_i\ge m$ and $u_i+u_j\le1$ for $i\ne j$. Thus $m\le1/2$. Subtract $m$ from each $u_i$ and divide by $1-2m$ when positive. This produces a nonnegative vector with pairwise sums at most one. Every such vector is in the convex hull of zero, the three coordinate vectors and $(1,1,1)/2$, by subtracting its smallest entry from all coordinates and rescaling in the same manner. The remaining three entries then have sum at most one. Undoing the transformations gives the claimed convex combination, using weight $2m$ on the half-vector to represent the last two coordinates with signs. Equality $m=1/2$ gives the half-vector directly.

If $a,b$ are the weights on $H,V$, Jensen gives $2-20\eta\le2+a-3b/4$. Moving at most $20\eta$ of the weight from $V$ to $H$ therefore puts $w$ within $80\eta$ of a point $z$ with $a\ge3b/4$. Such $z$ is a combination of $D,H$ and
$$
 (5,5,5,\pm2,\pm2)/7
$$
by combining each term from $V$ with three quarters of its weight of $H$. All pairings in this new list are at least one, and at least $4/3$ when either entry is outside $D$.

Suppose two distinct unselected sites both require this argument. Their scaled vectors $w,w'$ have pairing at most one by separation. The corresponding $z,z'$ therefore have pairing at most $1+320\eta$. Each combination has weight outside $D$ at most $960\eta$. For either, $\|z\|^2\ge2-350\eta$ and the mean of the squared norms in the combination is at most $2+960\eta$. Since two distinct members of $D$ are at squared distance two, the variance identity gives $\sum_{i<j}a_i a_j\le655\eta$ for the three weights on $D$. The largest is at least $1/4$, so the other two sum to at most $2620\eta$. The diameter bound four and the rescaling put $y$ within $10^5\eta$ of a root, proving the assertion.

Across any **selected** edge between two sites having such stars the second frame can be relabeled to differ from the first in operator norm by at most
$$
 \alpha=10^{10}\eta .
$$
Indeed, in first-frame coordinates let $r$ be the selected step label. At the second site the reverse step and shared sites for each selected label $s$ adjacent to $r$ lie within $2\eta$ of $-r,s-r$. All but at most one match roots of the second frame within an additional $10^5\eta$. If the reverse step is exceptional, a complete matched pair from $s,r-s$ supplies its match by summing the two roots, whose pairing is $-1$ by integrality. The error on the reverse label is then below $3\cdot10^5\eta$.

When the first site has at most two omissions, at most one whole pair is lost even with one additional exceptional comparison label. If three original omissions form a small triple, they are a clique and omit at most one of each pair. Again at most one whole pair is lost.

It remains to consider three first-site omissions that are not small. If the second site selects the reverse step, use the comparison list in that direction instead. Its comparisons at the first site have no exceptional near contacts, so again at most one whole pair is lost. If the reverse step is not selected, its matched reverse label at the second site must be vacant in the chosen list by separation. Augment the second list by the actual first site at the matched root position, using tolerance $4\cdot10^5\eta$. With at most two omissions the [approximate contact estimate](../a11/explicit.md) gives matches for every comparison at the second site, with error at most $2\cdot10^8\eta$ before adding the $2\eta$ comparison error. At most one whole pair is lost.

In every case the [reflection test](../../geometry/incomplete.md) applies. Pairings of the matched labels agree by integrality. As in [the quantitative comparison](../a11/explicit.md), the list generates the root system and contains a basis matrix with least singular value above $1/10$. The frame bound follows from $10\sqrt5\cdot3\cdot10^8<10^{10}$. If the first site has at most two omissions or its three omissions are small, the original $3\cdot10^5\eta$ error bound permits the stronger frame bound $10^8\eta$ used in [the degree reduction](tolerance5.md).

## 2. Bounded charts and a full set of reference positions

Start at any $a\in A$ with its frame as coordinates. Follow selected paths in $A$ up to length $D_0=10^7$, aligning frames successively. Every path ends within $10^{-56}$ of its ideal lattice endpoint, and the final relabeled frame differs by less than $10^{-56}$ from the initial frame. Indeed the frame drift is at most $D_0\alpha$ and the position drift at most $D_0\eta+\sqrt2\binom{D_0}{2}\alpha$. Actual endpoints coincide exactly when ideal endpoints do, by separation. Write $T_m$ for the lattice labels reached at depth at most $m$. Every label of $T_m$ has its prescribed neighbors in $T_{m+1}$ with at most three omissions.

At any lattice position $z$ absent from $T_m$, mark directions $r$ for which $z+r$ is absent at that depth. A position $z+s$ in its shell with three marked graph neighbors must be absent at depth $m-1$, since it already lacks $z$. Any previous absence persists at the preceding depth.

By [cross.py](cross.py) a closed root neighborhood spreads to the whole graph by this rule in at most 40 rounds. If $z$ is equal or adjacent to $T_i$, then each lattice neighbor $z+r$ is equal or adjacent to $T_{i+40}$ whenever that depth is available. Otherwise $z$ is absent at that depth and its shell has the closed neighborhood of $r$ marked, contradicting the hypothesis at depth $i$. Every lattice position within 600 of $a$ therefore lies in or adjacent to $T_M$ for $M=8\cdot10^6$, since a shortest root sum has at most $600^2/2$ terms by [the nonnegative pairing argument](../../geometry/root-cells.md). The lattice covering radius is $\sqrt{5/4}$. It follows that every point of space is within three of $A$, since a point at distance exactly three from $A$ would have a nearest anchor $a$ and this chart would give a site closer than three.

**Nearby anchors agree.** For $a,b\in A$ at distance at most 100 their two charts reach a common site. In each chart separately consider lattice positions in the physical ball of radius 500 about $a$. They are within 600 of either anchor. There are at least $\operatorname{vol}(B_{498})/2$ by the covering radius and cell volume two. A position absent at depth $M+2$ has a neighbor at depth $M$, hence at least 11 neighbors at depth $M+1$. Indeed the first neighbor has 12 graph neighbors in the shell and already lacks the center. Each site at depth $M+1$ can account for at most three such absences. Thus the number of reached positions at depth $M+2$ within 502 is at least $11/14$ times the initial count. Their actual sites are within 503.

At any point $x$, the sum of $(1-\|x-p\|^2)_+$ over packing sites is at most one. For the $k>0$ sites contributing positive terms this follows from $k\sum\|x-p\|^2\ge\sum_{p<q}\|p-q\|^2\ge k(k-1)$. Integration bounds the number in radius 503 by $7\operatorname{vol}(B_{504})/(2\operatorname{vol}(B_1))$, strictly less than $(11/14)\operatorname{vol}(B_{498})$ using $\operatorname{vol}(B_1)=8\pi^2/15$. Hence the two charts intersect. Aligning the two frames via that common site makes their operator difference at most $2\cdot10^{-56}$. When translating between charts the common site is within 503 of $a$ and 603 of $b$. The error in the label of $b$ in the chart of $a$ is therefore below $10^{-52}$, including the frame difference times 604.

Choose a maximal one-separated subset $\Gamma$ of
$$
 \{p+U_p v:p\in A,\ v\in D_5,\ \|v\|\le10\}
$$
containing $A$, by greedy enumeration. Write $\delta=10^{-50}$. In any chart at $a$ every member of $\Gamma$ within 80 has a lattice label at error below $\delta$ by the nearby-anchor comparison. Labels are distinct. Every lattice position within 70 is represented. Indeed a reached site at or adjacent to this position supplies a candidate within $2\delta$ of it, using the frame comparison and the reached path. By maximality there is a representative within one of that candidate and the lattice spacing forces the same label. In particular every point lies within $\sqrt{5/4}+\delta$ of $\Gamma$.

Call a position vacant when its representative does not belong to $A$. Within 50 of $a$ the earlier vacancy marking rule holds directly on these labels. Each occupied label has its selected neighbors exactly at their corresponding labels by the frame comparison, and each vacant position has an occupied neighbor by the path argument.

## 3. Nearest assignments and vacant crosses

Assign each site of $Y$ to any nearest member of $\Gamma$. Put $\tau=10^{-32}$. Consider a site whose assignment displacement is at least $\tau$. Use an anchor within three and write $z$ for the assigned lattice label, $w$ for the displacement from $z$ itself. Then $z$ is vacant, since the nearest distance is positive and below separation. Comparison with every neighboring representative gives
$$
 \|w\|\le\|w-r\|+2\delta,\qquad \langle w,r\rangle\le1+10\delta.
$$
After a signed permutation write $w=(a_1,a_2,a_3,a_4,a_5)$ in nonincreasing nonnegative coordinates. Since $a_1+a_2\le1+10\delta$,
$$
 2(a_1+a_4)-\|w\|^2\ge (1-10\delta)a_1-a_3^2+(2-2a_4)a_4\ge0.25\|w\|.
$$
Here $a_1^2+a_2^2\le a_1(a_1+a_2)$, $a_3,a_4\le(1+10\delta)/2$ and $a_3\le a_1$. For the last lower bound one may use $\|w\|\le\sqrt3 a_1+\sqrt2 a_4$ and $0.49a_1+0.99a_4$ as a lower bound for the middle expression. As $\|w\|\ge\tau-\delta$, the representatives of $z+e_1+e_j$ for $j=2,3,4$ would violate separation if occupied. All three positions are vacant.

In the vacancy rule three pairwise adjacent marks sharing a signed coordinate spread to exactly the eight directions sharing that signed coordinate, and one further mark outside these spreads to everything. This is the [finite check](cross.py) up to signed permutation. Since every vacancy has an occupied neighbor, the first triple above gives eight marks at $z$. They are the other eight adjacent vertices of the cross
$$
 K=c+\{\pm e_i:1\le i\le5\},\qquad c=z+e_1 .
$$
The position $c+e_1$ must be vacant as well since it already lacks eight neighbors. At each vertex of $K$ all neighbors outside $K$ are occupied. All these arguments stay within the radius-50 chart.

### Sites assigned to that cross

Consider **any** site assigned to a vertex $z'$ of $K$ in this chart, and write $x$ for its displacement from $c$. Replacing the displacement from $z'$ by its quotient by $1+10\delta$ puts it in the true Voronoi cell there by the preceding nearest comparisons. The new displacement $\bar x$ from $c$ differs from $x$ by at most $20\delta$. Take $z'-c=e_1$ by signed permutation. By sorting the remaining coordinates with signs, write $\bar x=(a,b,c_3,d,e)$ with
$$
 a\ge b\ge c_3\ge d\ge e\ge0,\qquad a+b\le2,\quad b+c_3\le1 .
$$
These follow by comparison with the other cross vertices and the lattice neighbors $u=(1,1,1,0,0)$ and $v=(2,1,0,0,0)$ relative to the center. Both $u,v$ correspond to occupied positions outside $K$, so both squared distances from $\bar x$ are at least $2-\nu$ with $\nu=100\delta$.

The inequality at $v$ gives $a\le1+\nu$ since $(1-b)^2+3c_3^2\le1$ by $c_3\le1/2$. The inequality at $u$ gives
$$
 b\le 2b-b^2\le(1-a)^2+\nu
$$
since $2c_3-3c_3^2\ge0$. In particular $\|\bar x-e_1/2\|^2\le0.4$. For $a\le0.3$ use $(a-1/2)^2+4a^2\le0.4$. For $0.3\le a\le0.5$ use $b\le0.3$ from the displayed inequality, and for $a\ge0.5$ use $b\le0.14$. Hence two sites cannot share a cross assignment by separation, because the ball of radius $\sqrt{0.4}+20\delta$ about the same midpoint has diameter below $\sqrt2$. Two sites both displaced less than $\tau$ plainly cannot share an assignment either. This proves injectivity globally.

Also $\|x\|^2\le1+20\nu$ for every assignee, and $\|x\|^2\le1-\tau/100$ for one displaced by at least $\tau$. For $a\le1/3$ use $\|\bar x\|^2\le5/9$. Otherwise
$$
 \|\bar x\|^2\le a^2+4(1-a)^4+12\nu .
$$
On $[1/3,1]$ this polynomial before the error is bounded by the secant $1-(4/27)(1-a)$ by convexity, and up to $1+\nu$ it is at most $1+3\nu$. For a displacement at least $\tau$ we have $\tau/2\le\|\bar x-e_1\|\le |1-a|+2b\le3|1-a|+2\nu$, hence $1-a\ge\tau/7$. Returning to $x$ proves both claims.

**At least one cross position is unassigned.** Otherwise there are ten assignees and one has displacement at least $\tau$. Their radii about $c$ exceed $0.4$ by separation. Normalize the directions and write $t_{ij}$ for their pairings. For distinct sites $t_{ij}\le200\nu$ by the squared-radius bounds. In the row of the large displacement one has $t_{ij}\le-\tau/400$ off the diagonal. At most one of these entries can be below $-0.9$, since two such directions would pair above $0.62$ by orthogonal projection. Thus at least one off-diagonal term $t_{ij}^2+t_{ij}$ is at most $-\tau/4000$ while each positive one is at most $400\nu$. The off-diagonal sum is negative. Yet the full sum is at least $10^2/5=20$ by the trace bound on squared Gram entries and nonnegativity of the total Gram sum. Its diagonal already contributes exactly 20, a contradiction.

## 4. Volume comparison

Move to their assigned positions just the sites displaced at least $\tau$, obtaining $X$. Every member is now within $\tau$ of its own distinct representative. The charts of [the local volume estimate](../a11/volume.md) hold on $X$ with error $3\tau$ by choosing an anchor within three and translating the radius-four labels by that of the center.

Use $H,F,e$ of the estimate on $X$ and let $M$ be the moved images. Each image in $M$ has an unassigned vertex on its cross. A root path of length at most two along the cross reaches it. The assigned vertex before the first unassigned one lacks a prescribed neighbor in $X$ by the gap between $\sqrt2$ and two. Thus $M$ lies within $1.5$ of $H$. Every endpoint of any too-close pair in $X$ lies within three of $H$ since at least one endpoint moved. Up to boundary errors, $|M|,|F|\le120000|H|$ by the packing count in the volume estimate. This costs at most $10^7\cdot3\tau\cdot120000$ per missing-star site, far below the $5\cdot10^{-7}$ gain.

For the average conclusion, counting in balls as in [the average proof](../a11/average.md) and allowing the same surface-order errors,
$$
 \sum b_Y\le\sum e+|H|+(1+120000)|M|\le\sum e+2\cdot10^{10}|H|.
$$
Every unmoved site outside $H$ farther than $3/2$ from $M$ uses only unmoved neighbors in the minimizing list. The remaining sites cost at most one each. With coefficient $10^{-18}$ this is covered by the remaining gains in the volume estimate. Bounded movement changes counts only at surface order. Thus the desired bound follows, including uniqueness at periodic equality.

Run `venv/bin/python sprint/a48/cross.py` from the repository root. See [the recorded checks](cross.log). The check of pair overlap there is for the separate [degree-to-star reduction](tolerance5.md).
