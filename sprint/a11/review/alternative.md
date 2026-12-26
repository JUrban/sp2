# A sharp alternative for the number of good neighbors in dimensions five through seven

Use separation $\sqrt2$ and count other sites within $3/2$ as neighbors. For any fixed $0\le\epsilon\le10^{-36}$, call a site good if it has all $N$ prescribed root neighbors within Euclidean error $\epsilon$ in some orthogonal frame. Other sites are bad.

**Theorem.** Suppose each bad site has at most $B$ bad neighbors, with the parameters below. The entire packing satisfies one column of bounds on good neighbors. In particular it cannot contain bad sites of both kinds.

| System | $N$ | $B$ | Low case | High case |
|---|---:|---:|---|---|
| $E_6$ | 72 | 39 | Each bad site has at most **4** good neighbors. Each good site has at most 17. | Every bad site has at least **29** good neighbors. |
| $E_7$ | 126 | 71 | Each bad site has at most **6** good neighbors. Each good site has at most 39. | Every bad site has at least **49** good neighbors. |

The bounds in bold are all attained even among periodic packings, for every indicated tolerance. In the high case every site has a prescribed star to tolerance $10^{-31}$ missing at most four or six positions respectively. Six omissions in $E_7$ have closed root neighborhood size at most 77. In the low case there is a uniform strict density gap. A packing without bad sites can satisfy the high-case statement vacuously.

For $D_5$ take $\epsilon\le10^{-85}$ and $B=19$. Either each bad site has at most **three** good neighbors and each good site at most ten, or every bad site with at least one good neighbor has at least **18**. The bounds three and 18 are both attained. A bad site with no good neighbors can coexist with a bad site attaining 18.

This refines the [degree-19](../../a48/tolerance5.md), [degree-39](../../a47/stars/strong.md) and [degree-71](../../a47/stars/seven.md) proofs using their definitions, finite charts and propagation tests. The marked status of bad sites is changed below.

## Five good neighbors in E6

Let $p$ be a bad site with at least five good neighbors. The [connected component argument](../../a47/stars/strong.md) gives a star of at least 68 sites within tolerance $10^{-31}$ if the graph on these good neighbors has a component of size at least five. In particular the site has at least $68-39=29$ good neighbors. If the largest component has three or four members, its connected triple and a good neighbor in another component give the same contradiction as there. Indeed the three possible boundary and overlap pairs $(34,10),(37,12),(38,13)$ all satisfy $b-1+17-o>39$. Two pair components, or one pair and two singletons, are also excluded by the tight pair test of that proof. These arguments use only five good neighbors.

Suppose all components are singletons and choose five of them. Write $S_x$ for the list of 20 bad sites forced by singleton $x$. Join $x,y$ when $|S_x\cap S_y|\ge7$. In the frame of $x$ the [face test](faces.py) for such a link places the doubled displacement to $y$ from $p$ within $10^{-9}$ of the supporting point of one of 12 tight groups. Each group has ten labels and all ten occur in $S_x\cap S_y$. Indeed every tight label corresponds to a site in $S_x$ within $3/2$ of $y$ by the near equality, so it is selected by the full good star there. Since its distance to $p$ is also below $3/2$, the two ideal labels at $y$ differ by a root, giving the assertion. Conversely every shared label lies in the tight set by the small-slack comparison. For two distinct groups the doubled pairings and sizes of intersection of their ten-sets are
$$
 (2,6),\qquad(-1,4),\qquad(-7,0).
$$

Take two linked neighbors $y,z$ of $x$. They have distinct groups by separation. First exclude the last two cases. Use the same single-site decomposition at $y$ as in the earlier proof. The ideal common positions seen from $p$ are $r_y/2\pm v$ for ten transverse lines, where $r_y$ is the undoubled ideal label of $y$ about $p$ in its own frame. For $r_z$ defined analogously put $t=r_y\cdot r_z/2$. In either of the last two cases,
$$
 t\le -1/8+10^{-7}\quad\text{or}\quad t\le-7/8+10^{-7},
$$
respectively. The [transverse moment identity](../../a47/stars/strong.md) $\sum vv^\top=3I$ on $r_y^\perp$ gives, for $m=|S_y\cap S_z|$,
$$
 m(1-t-10\epsilon)^2\le6(1-t^2).
$$
Indeed at most one label of each sign pair is shared, and a shared one satisfies $|r_z\cdot v|\ge1-t-10\epsilon$. Hence $m\le4$ or $m=0$ respectively. All those intersections already occur inside $S_x$ by the table. Then
$$
 |S_x\cup S_y\cup S_z|=60-10-10-m+m=40>39.
$$
This excludes the last two cases.

In the first case, if $y,z$ are unlinked, then $m\le6$. But the intersection of their tight groups already gives six shared labels inside $S_x$, so the same union count gives 40. Thus every pair of linked neighbors is linked.

The link graph is a union of cliques. Each clique has at most three members, since three tight groups cannot have doubled pairing two at all three pairs by the singleton face test. Consequently there are at most four links on five vertices. The sum of squared list multiplicities is at most $100+6\cdot20+8\cdot4=252$. Its minimum for 100 incidences among 39 positions is $39\cdot4+5(100-39\cdot2)=266$ by integrality. This contradiction proves the local claim.

## Propagating the high case

For $E_7$, the [seven-witness proof](cap71.md) shows that a bad site with seven good neighbors has at least 49 and possesses the prescribed star with allowed omissions. For either system distinguish the sites exceeding the appropriate low-case threshold. Mark all good sites and all distinguished bad sites. Unless we are in the low case, form the nonempty subset $A$ of distinguished sites and their good neighbors.

Every member of $A$ has the required star **in** $A$. For $E_7$ this is the [two-sided propagation and closure](cap71.md). For $E_6$ apply §§3–5 of [the degree-39 proof](../../a47/stars/strong.md). The good-site threshold 17 is unchanged. The new marked bad sites have stars by the preceding argument. An unmarked site has at most four good neighbors even before restricting to the chart, precisely the upper bound needed in those sections. All the source tests and the good-shell closure therefore apply. In both systems all good sites of $A$ have fully marked shells and all good neighbors of such sites also belong to $A$.

In fact $A=Y$. Take any packing site $y$ outside $A$. The [bounded chart argument](../explicit.md) for incomplete stars, with [the restricted six-omission geometry](cap71.md) in dimension seven, gives an anchor in $A$ within three. In its chart $y$ has a lattice label $z$ with position error at most $30\Delta$, $\Delta=2\cdot10^8\cdot10^{-31}$. The label cannot be reached at depth 106 since reached sites are in $A$ and within $\Delta$ of their labels. It has a neighbor reached at depth 102, say $p\in A$. In the chosen frame of $p$ the displacement to $y$ therefore differs from a root by at most
$$
 31\Delta+\sqrt2\cdot102\cdot15000\cdot10^{-31}<10^{-20}.
$$
If $p$ is good, its fully marked shell and the membership statement above give $y\in A$. If $p$ is bad, it is distinguished, so $y$ can only be an unmarked bad site.

In the latter case repeat the finite propagation chart starting at $p$ with $y$ entered at this additional root position. This is a passive label and never supplies a step, as in [the optional-neighbor construction](../../a48/tolerance.md). If a selected step reaches the same label, separation identifies the two entries. The entry error is below $10^{-20}$, so all path estimates and identification of actual neighbors from root positions remain valid. All good labels supply full stars, marked labels have the same allowed bounds on absences, and every bad label has at most $B$ present bad neighbors in its shell. Thus the same propagation test excludes this unmarked neighbor. This proves $A=Y$ and the high-case assertion.

In the low case the [ordered pair estimate](../../a48/density.md) gives coefficients $2653/59$ and $2485/31$, below 49 and 92 respectively. The [Fourier bound](../../a48/low.md) gives the strict gap. The high-case stars give the sharp density bound and mean-error estimate as before.

## The five-dimensional exception

Call a site distinguished if it is good with at least 11 good neighbors or bad with at least four. In the absence of distinguished sites the first alternative holds. Otherwise use the nonempty $A$ of distinguished sites and their good neighbors from [the five-dimensional reduction](../../a48/tolerance5.md). Each site in $A$ has 37 prescribed neighbors in $A$ to tolerance $10^{-80}$. Thus a bad site in $A$ has at least $37-19=18$ good neighbors. Every good site in $A$ has all its physical neighbors in $A$, and every good neighbor of a bad site in $A$ belongs to $A$.

We show that every good site is in $A$. Suppose $y$ is a good site outside. Then **no site of $A$ lies within $3/2$ of $y$**. Use [the reference set and cross assignment](../../a48/cross.md), with $\delta=10^{-50}$ and $\tau=10^{-32}$. Choose a chart about an anchor within three of $y$. The same chart is used for $y$, its neighbors and all nearby assignments and crosses. These comparisons use labels within 15 of the anchor, well inside the radius-50 validity region.

The label $z$ assigned to $y$ is vacant, since $y$ is within $\sqrt{5/4}+\delta$ of its representative. Every vacancy has an occupied neighbor. Hence the assignment displacement exceeds $\tau$, since otherwise a site in $A$ would be within $\sqrt2+2\delta+\tau<3/2$. The assigned label belongs to a vacant cross $K=c+\{\pm e_i:1\le i\le5\}$. All neighbors of its vertices outside the cross are occupied by $A$, including all labels of squared norm three about $c$. The cross estimates give $\|x\|<1.001$ for $x=y-c$. Take signed coordinates $x=(a,b,h,d,f)$ in decreasing nonnegative order.

The label $c+(1,1,1,0,0)$ is occupied. Consequently
$$
 (1-a)^2+2-2(b+h)+b^2+h^2+d^2+f^2 > (1.5-\delta)^2>2.249.
$$
Since $b<1$ and $h<2/3$ by the norm bound, $2(b+h)-b^2-h^2-d^2-f^2\ge2b-b^2\ge0$. This gives $a<0.502$. If $a\ge1/4$, then $2b-b^2<0.75^2-0.249$, giving $b<0.18$ and hence $\|x\|^2<0.4$. If $a<1/4$ this follows directly. We also obtain
$$
 2(a+b+h)<0.751+\|x\|^2 .
$$

Consider any neighbor $y'$ of $y$ within $\sqrt2+10^{-85}$. Its assigned label is vacant as well. If the assignment displacement is below $\tau$, a label outside $K$ has norm at least $\sqrt5$ about $c$, since all lattice labels have odd squared norm there and the triples are occupied. This would give distance from $y$ at least $\sqrt5-\sqrt{0.4}-\delta-\tau>3/2$. Otherwise the assigned label belongs to a vacant cross $K'$ of center $c'$ with $\|y'-c'\|<1.001$.

Distinct vacant crosses here are disjoint. At a shared vertex each would have to use the same eight adjacent vacant directions, which determine its center. They have no adjacent vertices either. Write $D=c'-c$ for the center difference. If the crosses differ, $D$ is a nonzero lattice vector and the two largest absolute coordinates $a',b'$ satisfy
$$
 \|D\|^2\ge\max(4a',2+2a'+2b').
$$
Indeed the shortest distance between cross vertices is at least two, so compare vertices on the same axis and then on different axes. By [integer enumeration](endpoints.py) either $\|D\|^2\ge10$ or its absolute coordinates sort to $(2,1,1,1,1)$. In the former case $\|y-y'\|\ge\sqrt{10}-\sqrt{0.4}-1.001>3/2$. In the latter,
$$
 D\cdot x\le2a+b+h+d+f\le2(a+b+h)<0.751+\|x\|^2.
$$
Thus $\|D-x\|^2>8-1.502-0.4=6.098$, and $\|y-y'\|>\sqrt{6.098}-1.001>\sqrt2+10^{-85}$.

It follows that every such neighbor is assigned to $K$. Injectivity gives at most nine, contradicting the 40 required at $y$. Hence all good sites are in $A$. All their neighbors are in $A$ as well, proving the claimed bound of 18 for bad sites with a positive number of good neighbors.

## Examples attaining all six endpoints

Write $R$ for the roots and $\Lambda$ for the lattice. In simple-root coefficients take the rows of the corresponding matrix as a set $Z$ of roots, using edges $13,24,34,45,56$ and also $67$ in dimension seven.
$$
 Z_6=\begin{pmatrix}
 0&0&-1&-1&-1&0\\
 0&0&-1&-1&0&0\\
 0&1&0&0&0&0\\
 1&0&0&0&0&0
 \end{pmatrix},
 \qquad
 Z_7=\begin{pmatrix}
 0&0&-1&-1&-1&-1&0\\
 0&0&-1&-1&-1&0&0\\
 0&0&-1&-1&0&0&0\\
 0&1&0&0&0&0&0\\
 1&0&0&0&0&0&0\\
 1&1&1&1&0&0&0
 \end{pmatrix}.
$$
Use the two packings
$$
 Y_-=Z\cup(Z+R),\qquad Y_+=\Lambda\setminus Z.
$$
They have precisely the same bad sites, namely $D=(Z+R)\setminus Z$. In either subset of the lattice, a site is good exactly when it retains all root neighbors, since the next lattice distance is two. All sites of $Z$ are good in $Y_-$, and all sites outside $Y_-$ are good in $Y_+$. Each site in $D$ has a root neighbor in $Z$ and another outside $Y_-$ by [direct counting](endpoints.py), so is bad in both. The [counts](endpoints.log) also verify that no site has bad degree above the respective cap.

In both dimensions the origin belongs to $D$. Its counts of neighbors in $Z,D,\Lambda\setminus Y_-$ are respectively $(4,39,29)$ and $(6,71,49)$. Thus the low and high bounds are both attained. For periodic examples repeat the finite set $Y_-$ or the deletion $Z$ at translations by $20\Lambda$. The modified sets and their one-step neighborhoods have radius at most $3\sqrt2$ about their centers, so these copies do not interfere.


In dimension five take the odd-sum translate of $D_5$ as $\Lambda$, with Cartesian
$$
 Z=\{\pm e_i:1\le i\le5\}\cup\{(3,3,1,0,0)\}.
$$
Use the same $Y_-,Y_+,D$ as above. The [same enumeration](endpoints.log) gives maximum bad degree 19 for both packings. At $p=(1,1,1,0,0)$ the three neighbor counts are $(3,19,18)$. As before the examples extend periodically, now with periods $20\mathbb Z^5$, since even the outermost modified positions and their neighbors lie within eight of their center. In $Y_+$ one may additionally insert the origin in each period. Its minimum distance to the surviving lattice sites is $\sqrt3>3/2$. This gives a bad site with zero good neighbors while leaving the counts at $p$ unchanged.
