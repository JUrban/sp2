# Independent check and a seven-witness variant of the E7 degree-71 theorem

Use the [degree-71 hypotheses](../../a47/stars/seven.md) at tolerance up to $10^{-36}$, with neighbors within $3/2$. This gives the same density, periodic equality and average-error conclusions. There is also a local strengthening.

**Every bad site with at least seven good neighbors has at least 49 good neighbors and a star of tolerance $10^{-31}$ with at most six omissions.** If there are six omissions, their closed neighborhood in the root graph has size at most 77. These conclusions hold even if some bad sites acquire exact good stars when taking a limit. No limit is needed in the proof.

Below $A[i]$ denotes the open root neighborhood, and $N[T]$ the union of closed neighborhoods. All finite checks here use the [simple-coordinate representation](faces.py), with [the degree-71 tests](cap71.py) and [output](cap71.log).

## The cut and the six-omission geometry

If $|T|\ge7$ and $|N[T]\setminus T|\le71$, the complement $Z=R\setminus N[T]$ has at most six members. Otherwise shrink $T$ and $Z$ to total size 55, keeping at least seven in each. The smaller side $F$ has size at most 27 and satisfies $|N[F]|\le71+|F|$. The [cut search](seven.py) excludes this as follows.

Fix the first root by transitivity. For a prefix $P$ of $F$, let $I$ be the remaining possibilities. Delete each $i\in I$ for which
$$
 |N[P\cup\{i\}]| > 71 + \min(27, |P|+|I|).
$$
Repeat until stable. The true remaining members of $F$ survive by monotonicity. Among them one may next use a root adding as many labels to $N[P]$ as possible, dropping candidates adding strictly more. This explains the second pruning by growth of $N[P]$. Reflections fixing $P$ pointwise preserve all earlier choices and tests, hence all current possibilities. At each prefix of size at least seven the search checks $|N[P]|>71+|P|$. The largest depth after pruning is eight. Now $|N[Z]|\le126-|T|\le71+|Z|$, proving the six-omission restriction. The star forced by the labels in $T$ has $|T|\ge126-6-71=49$.

Call any set through size five, or size six with closed neighborhood of size at most 77, allowed. The [chamber calculation](shape.py) independently verifies the contact and vacancy margins needed for [the explicit local charts](../explicit.md) with allowed omissions. In coordinates $x_i$ of pairings with simple roots, a dominant vector satisfies $x_i\ge0$, with squared norm $x^\top G^{-1}x$ for simple Gram matrix $G$. On removing an upward closed positive set, impose the remaining maximal pairings at most one. Boundedness follows from a positive coefficient on every coordinate in some retained constraint. To list vertices enumerate coordinate supports and solve as many independent tight equations as there are nonzero coordinates. At a vacancy use the rule adding a shell label $i$ to a missing set $D$ if $\{i\}\cup(D\cap A[i])$ is forbidden. Reflection in $i$ sends those omitted directions to the center and the missing neighbors viewed from $i$.

[The computation](shape.log) gives the same $15/8$ upper bound on vertex squared norm away from the highest root for allowed deletions. When four rounds fail to spread, the ratio of squared norm to twice the highest-root pairing is at most $7/8$. The inequalities pass to convex combinations in the required form. The search stops once both tests no longer apply, by monotonicity. A closed neighborhood spreads in three rounds. The spanning test uses both roots in each retained pair $s,r-s$ since given $r$ either one generates the other by reflection and negation. Every choice losing three whole pairs still generates the system. Thus the original contact comparison, chart and volume proof applies to stars with these allowed omissions.

## Seven good neighbors suffice

Use the witness construction and tight-face estimates of [the degree argument](../../a47/stars/strong.md). If a connected component of the good neighbors of a bad center contains seven sites, align seven of them along a tree and force the star. The reverse steps to the center give position error at most $D=(1+\sqrt2(600+12600))10^{-36}$ along all paths of first discovery. At stabilization all labels of $N[T]$ are realized within $2D<10^{-31}$, where $T$ are the good labels found. The cut just proved gives the stated conclusions.

Assume instead every component has size at most six. For a largest component of size $m\ge3$ let $T$ be its aligned labels. Its boundary of size $b=|N[T]|-m$ consists of bad sites. For any good neighbor $y$ in another component at least $33-m$ of its 32 forced neighbors of the center are bad. The [independent face tests](faces.py) bound the overlap $o$ with the first list. Whenever $b+33-m-o>71$ there is a contradiction. This covers all cases except $m=3$ and $(b,o)=(62,21),(56,16)$.

All tight-face arguments use doubled vectors as in [the audit](README.md). In a convex decomposition of the rescaled vector all but weight below $2\cdot10^{-23}$ lies on vertices tight on every required shared label. This follows from the same rational slack gap and the $1500\cdot10^{-36}$ position error at worst on the initial list. Renormalizing these vertices changes the doubled point by less than $10^{-20}$, including the scaling error.

* If $b=62$, at least 21 labels must be shared. There are exactly 12 vertices with at least 21 tight labels. Each has exactly 21, the sets are distinct, and each vertex has squared norm 16. Thus all required equalities force a single such vertex, impossible for an actual doubled site of squared norm near eight.
* If $b=56$, at least 15 labels must be shared. The qualifying tight subsets consist of 14 groups of size 16, pairwise intersections of size at most eight. Within each group a point $u$ of squared norm eight supports the entire group by $u\cdot w\ge8$. Thus $y$ in doubled coordinates is within $10^{-9}$ of $u$ by the squared-distance estimate in the earlier face proof. There is no singleton in another component, since it would need 17 shared labels. Choose a neighboring pair in another component. The pair must give two different groups whose points pair to four, since the finite test excludes any other pairing within one of four. Their tight sets then have union of size 27. But the pair forces 47 labels outside itself, of which at least 46 are bad, as at most one further good neighbor lies in its component. At most 27 of these bad sites can be shared with the initial list. This requires at least $56+46-27=75$ bad sites.

It remains to consider pairs and singletons. Each pair forces 47 bad sites, each singleton 32. Two pair lists overlap by at most 27. Otherwise one site in the second pair touches at least 14 labels of the first list. As verified for [the alternative box](faces.py), this gives a unique tight group of size 16 with a supporting point of squared norm eight. Its partner must touch at least 12 other labels outside this group. Every vertex qualifying for the partner has pairing at most $-2$ with the supporting point, impossible for two adjacent sites. A pair and a singleton overlap in at most 16.

### The singleton link graph has no triangle or $K_{2,3}$

Write $S_x$ for the 32 bad sites forced by a singleton $x$. Link two singletons when their lists share at least nine sites. In the tight-face test at $x$, a linked singleton $y$ has doubled displacement within $10^{-9}$ of the supporting point of a unique group. Each such group has 16 tight labels. These labels give **exactly** $S_x\cap S_y$.

Indeed every shared label lies in the tight set by the small-slack argument. Conversely, for a tight label $s$ the ideal distance from the candidate point to $s$ in physical coordinates is $\sqrt2$. The actual site of $S_x$ at that label is thus within $3/2$ of $y$ and must be selected by the full good star there. It belongs to $S_y$, since both it and the bad center are selected at $y$, and their labels differ by a root by the gap from $\sqrt2$ to two.

Distinct linked neighbors of $x$ use distinct groups by separation. The [face computation](faces.py) checks that among two different groups the only possibilities for the pairing of the doubled supporting points and the intersection size of the tight sets are
$$
 (8/9,8),\qquad (-56/9,0).
$$
For any three groups with all pairwise intersections of size eight, the triple intersection has size four. In particular there is no triangle, since a linked pair must have doubled pairing within $10^{-7}$ of $8/3$.

Suppose two singletons $x,y$ have at least two common linked neighbors. Write $a,b$ for their displacements from the bad center divided by $\sqrt2$, and $c$ for any common linked neighbor's displacement on the same scale. The second group possibility above is impossible. Indeed with $\gamma=10^{-7}$, in that case $a\cdot b\le-7/9+\gamma$, while $c\cdot(a+b)\ge2/3-2\gamma$ and all squared norms are at most $1+\gamma$. Thus
$$
 \|c-\tfrac32(a+b)\|^2\le16\gamma.
$$
This contradicts separation of the two common linked neighbors. Consequently $S_x\cap S_y$ contains eight sites in the list of each common linked neighbor. The same eight occur in every such list since $x,y$ are unlinked and therefore share at most eight.

Now if $x,y$ have three common linked neighbors, each pair among these three also has at least two common linked neighbors, namely $x$ and $y$. In the list at $x$ the three groups must therefore intersect pairwise in eight and jointly in four. Yet all three contain the same eight sites of $S_x\cap S_y$, a contradiction. This excludes $K_{2,3}$.

### Integer multiplicities

For $u=7,5,3$ singleton components these exclusions bound the number $L$ of links by $9,5,2$ respectively. For five vertices and maximum degree $d\ge3$, the independent neighborhood of a maximum-degree vertex receives at most two edges from each of the $4-d$ remaining vertices, giving at most $d+2(4-d)\le5$ edges. Otherwise the degree sum suffices. For seven vertices and $d\ge4$ the same argument gives at most $d+2(6-d)+1\le9$. If $d\le3$, ten edges would require six vertices of degree three and one of degree two. Choose a degree-three vertex not adjacent to the degree-two vertex. Its three neighbors of degree three require six edges to the other three vertices. Each of those three thus receives exactly two, so no two can be adjacent by triangle-freeness. This leaves only nine edges.

Choose seven good neighbors in whole components, or take four whole pairs if at least four pairs occur. This is possible by taking all pairs up to three and enough singletons in the former case. With $p$ pairs and $u$ singletons write $H=47p+32u=71q+r$ for $0\le r<71$. The sum of squares of the multiplicities of the forced lists is at least $71q^2+(2q+1)r$, by applying $(m-q)(m-q-1)\ge0$ to each integer multiplicity including zeros. Counting ordered overlaps gives the upper bound
$$
 H+27p(p-1)+32pu+8u(u-1)+16L .
$$
The [five comparisons](cap71.log) contradict this in every case. The largest component must therefore have at least seven members, proving the local claim.

## Two-sided propagation

Mark all good sites and all bad sites with at least seven good neighbors. Use a [finite chart](../../a47/stars/seven.md) on the radius-$20\sqrt2$ lattice ball from a marked site. Follow selected steps of marked sites in aligned frames, processing labels once at first discovery and ignoring steps leaving the ball. Reached labels are present. A first-discovery path including a final step has length at most $m=41^7$ by disjoint balls around ideal labels. Its error is at most $(m+15000\sqrt2\binom m2)10^{-31}<10^{-3}$, sufficient for separation and for every present root neighbor to count as a physical neighbor. In the interior a marked bad label has at most six absences in its shell. Any unmarked present label has at most six good positions in its shell, since seven would force $N[T]$ as above and at least 49 good neighbors. A bad site's shell contains at most 71 present bad labels. In particular any subset $D$ of its absences satisfies $|N[D]|\le71+h$ if there are $h$ absences. Similarly any subset of its good labels has closed size at most $71+g$ when there are $g$ good labels.

Suppose two adjacent present labels are a marked bad site $p$ and an unmarked bad site $q$. We exclude this by gradually reducing an upper bound $v$ on the number of absences at $p$ and good labels at $q$, starting at six. Common shell positions are the 32 rows $A[j]$ around the direction $j$ of $q$ from $p$. Reflection in $j$ identifies the two root graphs and preserves the row names. In these coordinates the back step at $q$ has the same label $j$.

The following description also applies after exchanging endpoints, good with absent and marked bad with unmarked bad. Indeed shell positions either have good labels, bad labels or are absent. An absence precludes any good neighbor in the chart, a symmetric restriction. The number of bad labels is bounded by 71 on either side. Each present bad row is adjacent to both endpoints. A marked bad row has at most $v$ absences because of its unmarked neighbor and an unmarked bad row has at most $v$ good labels because of its marked bad neighbor. The rest of the test uses only these facts. Thus to lower the bound it suffices to exclude exactly $v$ absences on the first side.

### The direct tests for $v=6,5,4,3$

For each possible set $Z$ of $v$ absences try every $j$ outside $Z$, up to pointwise stabilizing reflections. As in the cut search, one member of $Z$ can be fixed and at each augmentation monotonicity permits discarding any set already exceeding the final bound $71+v$ on closed size. Let $X=Z\cap A[j]$ and let $G$ be the good rows. Try all choices of $G\subseteq A[j]\setminus N[Z]$ with $|G|\le v$ consistent with the first budget below.

* In the first shell the exterior labels still eligible to be good are $F=R\setminus(N[Z]\cup N[j])$. At most $a=71+v-|N[Z]\cup(N[j]\setminus G)|$ of these may fail to be good. For row $i$ assigned unmarked bad one needs at least $|A[i]\cap(G\cup F)|-v$ such exclusions at its neighbors. At $v=6$, $a\le1$. In this case also test that after some allowed exclusions the remaining good-neighbor subset has closed size at most $71+v$. This uses reflection in $i$ to transport the indicated labels to the shell of the row.
* In the second shell $V=N[G]\cup(N[j]\setminus X)$ is present. Among $H=R\setminus(V\cup X)$ at most $71+v-|V|$ further labels can be present. Each marked bad row $i$ requires at least $|A[i]\cap Z|+|A[i]\cap H|-v$ such additions at its neighbors. All the indicated absences in $Z$ count at the row, including those outside the common rows. They are distinct from the positions corresponding to $H$ because the latter lie outside the first shell.

At either side and on any tested set of rows, the sum of positive requirements must be at most the sum of the largest column counts on those rows up to the budget. The [checker](cap71.py) branches on assignments of bad rows to the two classes, dropping rows that impose no positive first requirement if their assignment is undetermined. This relaxation retains every feasible branch. A row failing a condition individually for one class must belong to the other.

For a surviving branch the second test is repeated while enumerating the actual set of good labels in the second shell. Start from $G$ and add any exterior labels outside $N[X]$ up to the size limit $v$. With current set $T$ enlarge $V$ to include $N[T]$. The bound $71+v-|V|$ is valid for this prefix, and for this exact choice the tighter bound $71+|T|-|V|$ is necessary. A greedy search for a subset of rows violating that bound may discard a branch only when an explicit inequality fails. Surviving this search merely retains a candidate.

Finally keep $Z$ fixed. Every unmarked bad row required by a surviving branch must itself be an eligible direction to an unmarked bad site from the same first center. Thus all such rows must lie among the surviving directions, expanded under the reflections fixing $Z$ pointwise. The final comparison excludes all survivors. The same applies in the exchanged interpretation. These arguments invoke the preceding bound only on the original endpoints or rows adjacent to them. The final comparison uses another edge of the same first center and only its neighboring rows. Three steps cover the initial bounds. Allow two steps per decrease, including the comparison to another direction for the surviving branches, and two more for the final test. Thus 13 steps about the two endpoints suffice, inside the twenty-step chart even when those endpoints are up to two steps from its start.

### The final spectral test

Now $v=2$. In the first shell take the $r$ rows that are absent or unmarked bad, so $t=|X|\le r$. The complementary rows include the $g=|G|$ good rows. Exterior columns give the incidence matrix of [the independent check](incidence.py), with one zero column, one singleton per row and a matrix $M$ of 60 columns each incident to eight rows. The centered product on the rows has eigenvalues in $\{0,8,40\}$.

At most $71+2-33+g$ exterior columns are nongood. Each row has 16 exterior neighbors. An unmarked bad row sees at most two good labels altogether, and an absent row sees none. Each good row uses a good-neighbor slot at no fewer than $(r-16)_+$ of these $r$ rows since there are 15 neighbors among the rows. Remove the $t$ singleton columns of the absent rows, which are necessarily nongood. The remaining requirement is at least
$$
 14r+t+g(r-16)_+
$$
incidences using at most $40+g-t$ columns. In the exchanged interpretation use $32-r,g,t$ in place of $r,t,g$. If $z$ columns of $M$ and $w$ singletons are chosen, Cauchy after centering bounds the incidence count above by
$$
 w+zr/4+\sqrt{z(60-z)40r(32-r)/(60\cdot32)} .
$$
We can add columns up to budget since it is below 60, and use at most $r$ helpful singletons. The integer squared-gap tests leave only $(r,t,g)=(16,0,0),(16,1,1)$.

Use Cauchy **simultaneously** on the two sides. Write $d$ for the column counts of $M$ on the first 16 rows minus the constant four. Then $\|d\|^2\le40\cdot8=320$ and the other rows give $-d$. If the two choices of main columns are $P,Q$ and the total singleton count is $w$, then $|P|+|Q|=80-w$ and
$$
 d\cdot(\mathbf1_P-\mathbf1_Q)\ge128+3w.
$$
But $|P\triangle Q|\le40+w$ and $(128+3w)^2>320(40+w)$ for all $w\ge0$. This excludes the last cases. Hence all present root neighbors of a marked bad site are marked.

## Conclusion

Take distinguished sites to be good sites with at least 40 good neighbors or bad sites with at least seven good neighbors. In a good shell a label with six marked neighbors is marked. If all six are good, together with the center they supply seven good witnesses in the chart. If some neighbor is marked bad, the propagation result applies. Starting with at least 40 marked labels spreads to the entire shell since the second adjacency eigenvalue is at most 16 and $16\cdot40/126>5$. Starting with a closed neighborhood takes three rounds by [the check](cap71.log). Thus a good neighbor of a marked bad site or of a good site with a fully marked shell also has a fully marked shell.

As in [the earlier membership argument](../../a47/stars/strong.md), take the distinguished sites and their good neighbors. Every good site with a fully marked shell is distinguished or has a marked bad neighbor, so belongs to the subset. Every good site of the subset has a fully marked shell. The chosen neighbors of every member of this subset are therefore in it. If the subset is nonempty, its stars have allowed omissions and give the sharp density and mean-error bound. Otherwise the [mixed degree estimate](../../a48/density.md) gives
$$
 71+6+(126-71-6)\frac6{126-39+6}=\frac{2485}{31}<92,
$$
so the [Fourier bound](../../a48/low.md) gives a strict density gap, also covering the claimed coefficient since $b_Y\le1$ and $(1+10^{-7})7.98<8$. This proves the alternative degree-71 argument.
