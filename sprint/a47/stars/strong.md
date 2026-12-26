# Seedless sharp density in six and seven dimensions at defect degrees 38 and 64

Consider any packing $Y$ with minimum separation $\sqrt2$. Two sites are neighbors if their distance is at most $3/2$. For a chosen $0\le\epsilon\le10^{-36}$, call a site $p$ **good** if in some orthogonal frame every root $r$ in the indicated system has a distinct site within $\epsilon$ of $p+r$. All other sites are **bad**. Use roots of squared length two. Write $N$ for the number of roots and $d$ for the degree in the root graph (adjacency at inner product one).

**Theorem.** If each bad site has at most $B$ bad neighbors, the following sharp upper number densities hold. No good site is assumed to exist. Periodic equality forces the root lattice up to isometry. The [average error conclusion](../../a11/average.md) holds with $c=10^{-7}$, including all sites of $Y$.

| System | $N$ | $d$ | $B$ | Sharp density | $a$ | $b$ |
|---|---:|---:|---:|---:|---:|---:|
| $E_6$ | 72 | 20 | **38** | $1/\sqrt3$ | 21 | 7 |
| $E_7$ | 126 | 32 | **64** | $1/\sqrt2$ | 23 | 20 |

This strengthens the [earlier degree conditions](../../a48/density.md) by two and three respectively. The optimal degree thresholds for density remain open. The proof uses the earlier Fourier bound, alignment estimates, and methods of counting forced contacts. The new steps handle cuts with four exceptional vertices and use the counting estimates from both ends of a contact.

## 1. Reduction and finite graph facts

Call a site distinguished if good with more than $a$ good neighbors or bad with more than $b$ good neighbors. If there are no distinguished sites, the [mixed pair count](../../a48/density.md) gives, up to surface-order error, at most
$$
 B+b+(N-B-b)b/(N-a+b)
$$
ordered neighbor pairs per site. This is $2799/58$ or $3724/41$, below 49 or 92. Thus [the close-pair Fourier bound](../../a48/low.md) gives a strict density gap, also sufficient for the average estimate since the error is capped at one.

Otherwise take $A$ to consist of the distinguished sites and the good neighbors of distinguished sites. It suffices to obtain, throughout $A$, stars with at least $N-4$ selected neighbors in $A$ at tolerance
$$
 \eta=10^{-31}.
$$
Indeed the [explicit incomplete-star theorem](../../a11/explicit.md) allows four or five omissions respectively and applies to the whole packing. It also supplies the average inequality as in [the average proof](../../a11/average.md). The root lattices have no bad sites, giving attainment.

Write $R$ for the root set, $N[T]$ for the union of closed graph neighborhoods of $T\subseteq R$, and $N[j]$ for the closed neighborhood of $j$. Three facts are needed.

1. If $|T|\ge5$ and $|N[T]\setminus T|\le B$, then $|R\setminus N[T]|\le4$.
2. If $|Z|=4$ and $|N[Z]|\le B+4$, then $Z$ is a clique. Put $W=N[Z]$ and let $D$ consist of labels outside $Z$ with fewer than $5+B+4-|W|$ graph neighbors outside $W$.
   * In six dimensions $|W|=41$. There are nine labels in $D$, all in $W$. Each has exactly four graph neighbors outside $W$, at least three in $Z$ and at most four in $D$. Also $|N[j]\setminus W|\ge4$ for every $j\notin Z$.
   * In seven dimensions $|W|=66$. There are at most four labels in $D$. At most one $j\notin Z$ has $|N[j]\setminus W|\le5$.
3. Starting with any closed neighborhood marked, repeatedly marking labels with at least four marked graph neighbors reaches the entire graph. The same holds starting with any $a+1$ marks. For the latter use the [second adjacency eigenvalue bound](../../a48/README.md) of $d/2$. If $L$ is the nonempty set left over, its average external degree is at least $(d/2)(1-|L|/N)\ge d(a+1)/(2N)>3$.

See [strong.py](strong.py) and [the output](strong.log). For fact 1 choose a subset on each side $T,R\setminus N[T]$. Each side of size at least five contains a triple of external boundary larger than $B$, a quadruple with boundary larger than $B$ and no such triple, or a quintuple all of whose triples and quadruples have smaller or equal boundary. The checker enumerates those possibilities, allowing supersets of the last family. Transitivity places a member of the chosen first subset at a fixed root. For each pair the [disjoint-path certificate](../../a48/README.md) gives at least $B+1$ distinct boundary vertices. The numbers of certificates are 21,429 and 52,440 respectively. Fact 2 is checked on all quadruples through one root. The first claim of fact 3 takes three rounds in both graphs.

## 2. A star at each distinguished bad site

Mark **every good site** and **every distinguished bad site**. Marks here are attached to sites and independent of frames. We first choose a star of at least $N-4$ neighbors in the packing at tolerance $\eta$ at each marked site. For a good site take its full star.

Use [the quantitative estimates](../../a11/explicit.md) throughout with $e=10^{-36}$, keeping the labels defined at the chosen $\epsilon$. Every good site has precisely its $N$ chosen neighbors. The frames across neighboring good sites can be relabeled to differ in operator norm by at most $100e$. At a distinguished bad site $p$, consider connected components in the graph on its good neighbors.

**A component with at least five members suffices.** Choose a connected subtree on five vertices and align along its edges. The five frames differ from the first by at most $400e$ and the five positions relative to $p$ differ from distinct roots by at most $600e$, by taking the reverse steps. As in [the witness argument](../../a48/tolerance.md), let $T$ start with these five good labels. Force $N[T]$ using the stars at $T$, add every good label found and repeat. Along any first-discovery path at most $N$ additional alignments are needed. Thus the frame error is bounded by $(400+100N)e$. Taking each good site's reverse step to $p$ bounds its position error by $D=(1+\sqrt2(400+100N))e$. Every forced label has position error at most $2D<\eta$. The reverse labels agree with the forced ones since every forced position is within $3/2$ of $p$ and $3D$ is less than the root spacing. Repeated labels give identical sites by separation. At stabilization $|N[T]\setminus T|\le B$. Fact 1 proves the star claim.

**Components of size two to four.** Suppose all components have size at most four. The members of any component align to a common frame as above. Their labels $T$ at $p$ form the same graph as the component by the gap between $\sqrt2$ and two. Every label in $N[T]$ is forced to error below $1200e$. Those outside $T$ are bad by connectivity. Thus a four-member component is a clique by fact 2.

For a connected subset $F$ of two or three members, the following are the pairs of boundary size and upper bound on the number of its boundary labels shared with the forced list of a good site $y$ in another component.

| Dimension | Pair | Connected triple |
|---|---|---|
| 6 | $(29,10)$ | $(34,10),(37,12),(38,13)$ |
| 7 | $(47,16)$ | $(56,16),(61,16),(62,21)$ |

These are [the earlier overlap tests](../../a48/exceptional.md). For stability use [the vertex slack argument](../../a48/tolerance.md). In physical coordinates about $p$, $y$ pairs with labels in $F$ to at most $2-2/G+5000e$ for $G=4/3,3/2$ respectively. This follows from the good-star gap $\|y-x\|\ge2/\sqrt G-2e$ for $x$ in $F$. Pairings with boundary labels are at most $1+5000e$ by separation and at least $1-5000e$ when shared. The errors allow for the $1200e$ label error. After doubling both vectors divide the variable by $1+20000e$. The point is inside the rational test polytope, with total slack on the shared labels at most $126\cdot5\cdot20000e<10^{-6}$. Vertex denominators are at most $10^6$, so some vertex has zero slack on all shared labels.

If the largest component has size three or four, take a connected triple in it. At most one other good member is subtracted from the triple boundary. A good site in a different component exists by the distinguished count and forces at least $d-3$ bad labels. In every triple row the boundary minus one plus $d-3$ minus the overlap exceeds $B$, a contradiction.

It remains to consider only pairs and singletons. We need some more information about the tight faces of the overlap polytopes.

### Geometry of large overlaps

In the overlap test use a single good neighbor $x$ of $p$ or a pair from one component. Assume the good site $y$ being tested belongs to another component. The coordinates here are doubled, so ideal roots have squared length eight. The test for one label is the same as for a pair with the second label removed from the initial set. Use the same error bounds as above. Write $z$ for the number of shared boundary labels needed for this test.

| Initial set | Dimension | $z$ |
|---|---:|---:|
| Singleton | 6 | 7 |
| Singleton | 7 | 9 |
| Adjacent pair | 6 | 10 |

The [checker](strong.py) groups vertices by the set of tight boundary inequalities. In each row there are 12 different tight sets of size at least $z$, with pairwise intersections smaller than $z$. In each group there is a vertex $u$ with $|u|^2=8$ and $u\cdot w\ge8$ for every vertex $w$ in that group.

Consequently any $y$ sharing at least $z$ boundary labels is, in doubled coordinates, within $10^{-9}$ of the corresponding $u$. Indeed, express the point of the polytope obtained by scaling as above as a convex combination of vertices. The total weight on vertices missing any required equality is at most
$$
 10^6\cdot126\cdot5\cdot20000e<2\cdot10^{-23}.
$$
Renormalize the remaining weights. All remaining vertices are in the same group, so their combination $v$ satisfies $u\cdot v\ge8$. Since the polytope has diameter below 24 and the scaling error is at most $10^5e$, $v$ differs from the original doubled point by less than $10^{-20}$. Thus $|v-u|^2\le |v|^2-8<10^{-18}/2$, as claimed.

For singletons, call two good sites in singleton components linked if their lists of bad contacts forced about $p$ share at least $z$ labels. Fix one such site $x$. Distinct linked neighbors of $x$ give distinct vertices $u$ by separation. The checker verifies that each $u$ pairs with the doubled ideal label of $x$ to $c=2,8/3$ respectively. Hence any two linked sites have doubled pairing within $10^{-7}$ of $c$. Among the 12 candidate vertices any pairing of distinct ones is either $c$ or differs from it by at least one, so two linked neighbors which are themselves linked must give a pairing exactly $c$ between their two vertices. The checker excludes a triangle at pairing $c$ among the 12 vertices in dimension six, and even a single such pair in dimension seven. Thus the graph of links has clique number at most $r=3,2$ respectively.

### Counting singleton and pair components

Suppose there are $k=8$ or 11 singleton components in dimensions six or seven respectively, choosing only this many if necessary. Each forces a list of $d$ bad labels. Any two lists overlap in at most $d/2$. Indeed at one site $x$ the ideal common labels are paired as $s,r_x-s$ for $r_x$ the ideal label of $x$ about $p$, in undoubled coordinates. If both are shared with $y$ this gives $y\cdot r_x\ge2-20e$ by the two near contacts, contradicting separation of $x,y$. The number of linked pairs is at most $H=\lfloor(r-1)k^2/(2r)\rfloor$ by [Turán's bound](cliques.md). Cauchy on the multiplicities of the lists would therefore require
$$
 (kd)^2\le B\big(kd+(z-1)k(k-1)+(d-2(z-1))H\big),
$$
false in both cases.

In seven dimensions each pair component forces 47 bad labels, and two such lists overlap by at most 32 using the pair table once for each member of the second pair. Six pairs are impossible since $(6\cdot47)^2>64(6\cdot47+30\cdot32)$. Thus there are at most five pairs and ten singletons, contradicting the distinguished count.

In six dimensions a pair and a singleton are incompatible since $29+20-10>38$. With only pair components choose four pairs. They force four lists of 29 bad sites with pairwise overlaps at most 20. The multiplicities $m_i$ on 38 bad labels, padded with zeros, satisfy
$$
 356=7\cdot116-12\cdot38\le \sum m_i^2\le116+12\cdot20=356,
$$
using $(m_i-3)(m_i-4)\ge0$. Every overlap must be 20. Fix two of the pairs. The members of the second pair therefore each touch ten boundary sites of the first pair and the two ten-sets are disjoint. The pair row in the tight-face test applies. The corresponding vertices $u$ have pairing $-5$ by direct verification for every such pair of disjoint tight sets, since the maximum tight count is ten. But the doubled actual sites have pairing within $10^{-7}$ of 4 because they are neighbors of one another and of $p$ in good stars. This contradiction proves the star claim.

## 3. Finite charts

Fix all the choices of stars from §2. Starting at any marked site, follow selected steps from marked sites, keeping ideal lattice labels within the closed ball of radius $10\sqrt2$ about the initial ideal position. For each newly discovered label process its selected steps once if marked. Unmarked sites do not supply steps. This construction allows selected steps that do not have a selected reverse.

In detail, assign the starting site its own frame as reference. From a marked label use its aligned frame to add the corresponding root steps, ignoring endpoints outside the ideal ball. For a reached marked site the [comparison across a selected edge](../../a11/explicit.md) gives frame error at most $15000\eta$ relative to the preceding aligned frame. A path of first discoveries including one final step has length at most $m=21^7$, by disjoint balls of radius $\sqrt2/2$ about ideal labels. The actual endpoint therefore differs from the ideal one by at most
$$
 (m+15000\sqrt2\textstyle\binom m2)\eta<10^{-7}.
$$
By both separations, repeated labels always yield the same site, and different labels yield distinct sites. This proves consistency inductively. There is no need to identify the chart with the entire packing nearby.

In this chart call reached lattice labels present, retaining their physical good, bad and marked status. At interior positions the following rules hold.

* Every good label has its entire root shell present and these are all its physical neighbors. Every marked label has at most four absent positions in its shell.
* A bad label has at most $B$ bad labels in its shell, since all present root steps in the chart have physical length below $3/2$.
* Any bad label with at least five good labels in its shell is marked. Indeed if $T$ are the good labels there, all of $N[T]$ in this shell is present by the full good stars. Fact 1 gives at least $N-4-B>b$ good labels.

These rules use only root steps. In what follows we use an interior label only when the positions required for the assertion lie in the ideal ball. Chart membership is fixed before counting any absences.

## 4. Propagation through a marked bad site

We prove that all present root neighbors of a marked bad site $p$ are marked. Let $J$ be the good labels in its shell, $Z$ the absent labels, $h=|Z|\le4$. We have
$$
 |R\setminus J|\le B+h,\qquad J\cap N[Z]=\varnothing.
$$
Suppose $q=p+j$ is present and unmarked. It is bad. Let $T$ consist of all good directions in its shell, in this same chart. Thus $|T|\le4$ and $N[T]$ at $q$ is present.

Call such an unmarked neighbor **weak**. Partition the $d$ graph neighbors of $j$ in the shell at $p$ into the marked rows $S$ and all remaining rows $L$, including absences. Write
$$
 k=|S|,\quad l=d-k,\quad g=|J\cap S|,\quad t=|Z\cap L|\le h .
$$
These rows are the common root positions for $p,q$. In the shell at $q$ they are the neighbors of $i=-j$, the direction back to $p$, identified by reflection in $j$, mapping $s$ to $s-j$ for each row $s$. In particular $g=|T\cap N[i]|$. The two exterior sets, outside $N[j]$ or $N[i]$ respectively, need not coincide. The incidence matrix from the rows to the exterior in either graph has one zero column, one singleton per row and a matrix $M$ with 30 or 60 columns of constant sum 6 or 8 respectively. Each row has $d/2$ exterior neighbors and $d/2-1$ neighbors among the rows. See [the earlier source argument](../../a48/exceptional.md).

**An upper bound on $k$ from the shell of $q$.** Put $W=N[T]$ in this shell and $V=W\cup N[i]$. All members of $W$ are present, $|W|\le B+|T|$ and exactly $t$ members of $N[i]$ are absent. Call these $X\subseteq N[i]\setminus W$. Thus at most
$$
 B+|T|-|V|+t
$$
positions outside $V$ are present. Try every set $P$ of that size outside $V$, allowing supersets of the actual present labels. If each marked row has at most $m$ omissions, a necessary condition on a marked row $s$ is
$$
 s\notin X,\qquad |N[s]\setminus((V\setminus X)\cup P)|\le m .
 \tag{1}
$$
Indeed all absences counted here are also omissions in the shell of that marked site. This gives an upper bound on $k$ by counting eligible rows. The six-dimensional checker fixes one member of $T$, uses reflections fixing it to reduce choices of $T$, then reflections fixing $T$ pointwise to reduce choices of $i$. It tests all $X,P$ in each applicable case.

### Excluding four omissions

Suppose $h=4$. Fact 2 applies to $Z$ since $|N[Z]|\le B+4$. Outside $N[Z]$ all but at most $B+4-|N[Z]|$ labels are good. Therefore any weak label in the shell of $p$ belongs to the set $D$ of fact 2, since otherwise it has at least five good neighbors there.

In dimension six this gives $g\ge3$ and $t\ge3$. At most four rows are weak since $j\in D$, hence $k\ge20-4-4=12$. For both $|T|=3,4$ the upper test (1) with $m=4$ instead gives $k\le10$ and $k\le7$ respectively.

In dimension seven we have $k\ge32-t-4\ge24$. At $q$ the marked rows have at least $12k+t(k-16)$ incidences with present exterior labels. Each row has 16 exterior neighbors and can have at most four omissions. Each absent row already consumes an omission at no fewer than $k-16$ marked rows. The exterior labels number at most $64+4-(33-t)=35+t$. The largest column sum is eight, but $12k+t(k-16)\ge288+8t>8(35+t)$.

Thus a marked bad site adjacent to a weak site has at most three omissions. This applies also to **all marked rows** at $q$. Good rows have no omissions.

### The two incidence bounds

Now $h\le3$. Throughout a given test let $u$ be an established upper bound on the number of good neighbors of **any** weak site adjacent to a marked bad site. We start with $u=4$. Thus $|T|\le u$, and $g\le u$.

At $p$, at most $E=B+h-(d+1)+g$ exterior positions are outside $J$. They receive at least
$$
 (d/2-u)l+ut+g(l-d/2)_+
 \tag{2}
$$
incidences from $L$. Each such row has at most $u$ good neighbors, and an absent row has none. Each good row uses a good-neighbor slot at no fewer than $(l-d/2)_+$ rows in $L$.

At $q$, at least $d+1-t$ positions of $N[i]$ are present, including $p$. There are at most $B+u$ present positions in all. Each good row forces its exterior singleton. After excluding these singletons, at most $C=B+u-1-d+t-g$ exterior positions are present and they receive at least
$$
 (d/2-3)k+2g+t(k-d/2)_+
 \tag{3}
$$
incidences from $S$. A marked bad source has at most three omissions, and a good one gains three before subtracting its singleton. Each absent row consumes one omission at no fewer than $(k-d/2)_+$ source rows.

### Seven dimensions

First exclude $|T|=4$. In that case $|W|=66$ by fact 2 and at most two labels outside $W$ are present at $q$. A marked bad neighbor $s$ of $q$ must have $|N[s]\setminus W|\le5$ since it omits at most three positions. Fact 2 permits only one such neighbor, already $p$. Thus $k\le4$ and $l\ge28$. With $u=4$ in (2) we need at least $12\cdot28$ incidences, but $E\le38$ and each column has at most eight.

With $u=3$, the [spectral test](../../a48/exceptional.md) excludes (2) and (3) holding simultaneously. For $r$ rows, $w$ singleton columns and $z$ columns of $M$ the sum is at most
$$
 w+zr/4+\sqrt{\frac{z(60-z)}{60}\frac{40r(32-r)}{32}} .
$$
Here 40 is the second eigenvalue of $MM^\top$ after removing the constant mode, and the estimate is Cauchy after centering. The checker allows $0\le w\le r$ and $w+z=E$ or $C$, since nonnegative columns can be added up to these counts. The rational squared-gap tests exclude all 1,220 parameter choices.

### Six dimensions

For $u=4$ one may add $(l-t-9)_+$ to (2). Indeed any weak site $q'$ in the shell of $p$ with four good neighbors has a set $T'$ of four good labels at $q'$ with $|N[T']|=41$. At most one other position of that shell is present. Fact 2 says the closed neighborhood of the label pointing back to $p$ has at least four positions outside $N[T']$, so at least three of those are absent. Thus $h=3$ and all three absences at $p$ are graph neighbors of the label of $q'$. Among the $l-t$ weak rows at most nine can have this property. If $Z$ is nonempty fix one of its members. It sees at most nine rows if itself a row, at most six if exterior. If $Z$ is empty no such $q'$ is possible.

Take each subset $L$ of the 20 rows. Compute the column sums on $L$ and the complementary sums on $S$, including the singleton columns. For given $g,h,t,k$ use the largest $E$ or $C$ entries on the respective sides, allowing all $k$ singletons even in (3). If $h-t\ge2$ then $43-g\le B+h$, since the union of $N[j]$ with the closed neighborhoods of any two exterior absent labels has size at least 43 by direct enumeration and contains at most $g$ good labels.

The $2^{20}$ subsets give 945 distinct sorted profiles. The following table records the number of surviving parameter tuples $(g,h,t,k)$ and the additional upper test from (1), now with $m=3$.

| Bound $u$ | Tuples passing both necessary incidence tests | Additional exclusion |
|---:|---:|---|
| 4 | 240 | $|T|=4$ impossible |
| 3 | 87 | $|T|=3$ impossible |
| 2 | 0 | All cases excluded |

For the first two rows, enumerate $T$ of size exactly $u$ in the shell of $q$, and the direction $i$ there pointing to $p$. The upper count from (1) is always less than the least surviving $k$ for the given $g=|T\cap N[i]|$ and $t$. This justifies decreasing $u$ in the next row. It completes the proof that no weak neighbor of a marked bad site is possible.

## 5. Good shells and membership in the selected subset

At a good site, a label with at least four marked graph neighbors must be marked. If one of the four is bad use §4. Otherwise the four and the good center are five good witnesses. Thus fact 3 marks the whole shell of a distinguished good site. Every good neighbor of a marked bad site also has a fully marked shell, since the predecessor and the $d$ common labels are marked by §4, giving a closed graph neighborhood. Similarly, any good neighbor of a good site with a fully marked shell itself has a fully marked shell. All neighbors within $3/2$ of a good site are precisely those in its chosen star.

For clarity about chart extent, §4 uses only the starting label, its shell, the shell of $q$ and those of neighbors used as sources. The four-omission test uses at most three root steps about its starting site. Each successive decrease of the bound on weak sites uses the preceding conclusions at sources or weak neighbors in the same shell. Even allowing one extra step for each of the two decreases and another for the last application, six steps about the starting label suffice. In the good-shell argument one may start the chart at the good site, process one neighboring predecessor and apply §4 at most two steps from the start. All positions used are inside the ten-step radius of §3. Propagation inside a shell changes which labels are known to be marked and requires no further enlargement of this radius.

A good site with a fully marked shell belongs to $A$, since it is distinguished or has a marked bad neighbor. Every good member of $A$ has a fully marked shell by the preceding argument. Its good neighbors do also, and its bad neighbors are distinguished. At a distinguished bad site, every chosen neighbor is marked by §4 and hence distinguished or a good neighbor of a distinguished site. Therefore all chosen neighbors of members of $A$ belong to $A$. This proves the claimed hypothesis of the explicit incomplete-star theorem.

## Replay

From the repository root with assertions enabled, run

~~~sh
taskset -c 9 venv/bin/python sprint/a47/stars/strong.py
~~~

For comparison, [periodic counterexamples](../../a48/layers.md) prevent the periodic uniqueness and average claims at degrees 40 and 72 respectively. The checker imports the Cartesian root, incidence matrix, path and polyhedral routines of [a48](../../a48/README.md), using SymPy and pplpy. [Our audit](README.md) covers the earlier Fourier and propagation arguments. The proof here gives a sufficient condition for sharp density. It does not assert unrestricted optimality or force arbitrary packings under the hypothesis to be lattices.
