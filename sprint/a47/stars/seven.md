# Seedless sharp density in dimension seven at bad degree 71

Let $Y\subseteq\mathbb R^7$ have minimum separation at least $\sqrt2$, and let $R$ be the 126 roots of $E_7$ of squared length two. Neighbors are other sites within $3/2$. Fix $0\le\epsilon\le10^{-36}$. A site is good if in some orthogonal frame every root describes the displacement to a distinct site of $Y$ within error $\epsilon$. All other sites are bad.

**Theorem.** Suppose each bad site has at most **71 bad neighbors**. The upper number density is at most $1/\sqrt2$. Equality is attained by $E_7$ and periodic equality forces $E_7$ up to isometry. In every ball $D$ of radius $L\ge1$,
$$
 \#(Y\cap D)+10^{-7}\sum_{p\in Y\cap D} b_Y(p)
 \le \operatorname{vol}(D)/\sqrt2+O(L^6),
$$
where $b_Y$ is the [best full-star error capped at one](../../a11/average.md). The boundary constant is uniform. There is no assumption of a good site.

The [degree-72 stacks](../../a48/layers.md) give periodic equality with positive mean error for these tolerances. Thus 71 is optimal for the uniqueness and mean error conclusions. The largest degree for the density inequality alone is open.

The proof strengthens the [degree-64 result](strong.md) using the shapes of the six possible omissions, a count over randomly selected edges, and a symmetric test at two neighboring shells. The numerical inputs beyond those already proved are in [sixholes.py](sixholes.py) and [seven.py](seven.py).

## 1. Graph and geometric reductions

Use $A[i]$ for the 32 graph neighbors of $i\in R$, with adjacency at inner product one, $N[i]=A[i]\cup\{i\}$, and $N[T]=\bigcup_{i\in T}N[i]$. Put $B=71$. Call an omission set allowed if it has size at most five, or size six with closed neighborhood of size at most $77$. This property passes to subsets and is preserved by root automorphisms.

**Boundary lemma.** If $|T|\ge7$ and $|N[T]\setminus T|\le B$, then $Z=R\setminus N[T]$ is allowed.

Indeed, the two nonadjacent sides $T,Z$ have total size at least 55. If both had size at least seven, shrink them to total size 55 preserving at least seven on each side. The smaller side $F$ has $7\le |F|\le27$ and $|N[F]|\le B+|F|$. The finite check **cuts** excludes this. Once $|Z|\le6$, the inclusion $N[Z]\subseteq R\setminus T$ gives $|N[Z]|\le B+|Z|$.

For the check, order the elements of a hypothetical $F$ greedily. Put its first member at label zero by transitivity. For a prefix $P$, write $W=N[P]$ and let $U$ be the remaining candidate labels. The final size is at most $h=\min(27,|P|+|U|)$. Prune if $h<7$ or $|W|>B+h$. Try each next $j\in U$ with $|W\cup N[j]|\le B+h$. Since we may choose a maximizer of $|N[j]\setminus W|$ among remaining members of $F$, keep only candidates with no larger gain at this step, removing $j$ itself. Root reflections fixing the entire prefix preserve all these restrictions, so one $j$ per orbit under them suffices. The test checks the bound at every prefix with at least seven members and reaches no viable prefixes beyond depth nine.

We also need all sets $T$ of sizes three through six with $|N[T]|\le B+|T|$. For each final size, **small** grows sets from label zero, keeping the closed size below or equal to this final upper bound. This is safe by monotonicity. After each augmentation it keeps representatives under the reflections fixing zero. Every desired orbit occurs since any permutation reducing a prefix also transports all its possible extensions. The permutations and transitivity are checked in [the Cartesian shell implementation](../../a48/exceptional.py).

### Explicit incomplete stars with allowed omissions

The [incomplete-star theorem at tolerance $\eta=10^{-31}$](../../a11/explicit.md) and its [average estimate](../../a11/average.md) remain true in dimension seven for allowed omissions. For clarity, the hypothesis here is a nonempty subset of packing sites, each with selected neighbors **in that subset** for every direction except an allowed omission set. The conclusion applies to the whole packing.

Here are all changes in that proof. At a vacancy use the following spreading rule on its shell. If $D$ is the current absent set, add a label $i\notin D$ when
$$
 \{i\}\cup(A[i]\cap D)
$$
is forbidden, meaning it is not allowed. This is sound in the bounded charts of that proof. At an occupied $i$ the vacancy and these adjacent absences require omissions in the directions $-i$ and $s-i$ for $s\in A[i]\cap D$. Reflection in $i$ transports the displayed set to those directions. A single spreading round costs one depth as before.

Write $Z(w)=\{r\in R:r\cdot w>1\}$. The [gap check](sixholes.py) proves the following statements with the same constants as before.

* If $Z(w)$ is allowed, its vector $w$ in the dominant chamber is a convex combination of the highest root and points of squared norm at most $15/8$.
* If $Z(w)$ does not spread in four rounds, then $\|w\|^2\le(7/4)\max_{r\in R} r\cdot w$.
* Every closed neighborhood spreads in three rounds. In the comparison across an edge in direction $i$, retaining $i$ and one representative from each of any 13 of the 16 pairs $s,i-s$ in $A[i]$ generates all roots under reflections.

For the first two claims the checker traverses upward closed positive-root sets, adding a maximal remaining root at each step. The conditions for pruning, forbidden omissions or spreading within four rounds respectively, persist under enlargement. In the dominant chamber the bounds $r\cdot w\le1$ for maximal remaining roots imply all remaining bounds. For each tested polytope the checker verifies boundedness and checks the vertex inequalities, sufficient by convexity. For the last generation claim it tests all $\binom{16}{3}$ choices of lost pairs at one fixed root. At most three whole pairs can be lost when six labels are omitted.

Thus the approximate contact comparison, the $15000\eta$ frame bound across selected steps, the depth-110 chart construction and the volume estimate of the cited proof apply unchanged. In particular they give the coefficient $10^{-7}$, with no transfer of packing sites needed. These frame comparisons also apply locally across any selected step whose two endpoints have such stars into the packing.

## 2. Obtaining the stars

Call a site distinguished if good with more than 39 good neighbors, or bad with more than 15 good neighbors. If there are no distinguished sites, [the mixed count](../../a48/density.md) bounds ordered neighbor pairs per site, up to boundary error, by
$$
 71+15+(126-71-15)\frac{15}{126-39+15}=\frac{1562}{17}<92.
$$
Indeed good sites have 126 neighbors and require at least 87 bad ones. The [Fourier bound](../../a48/low.md) gives a strict density gap, sufficient for the stated average estimate since $(1+10^{-7})7.98<8$.

Otherwise mark every good site and every distinguished bad site. We first construct stars with allowed omissions into $Y$ at every marked site. Good sites already have full stars. Let $p$ be a distinguished bad site. Consider the graph of its good neighbors, with edges at distance at most $3/2$.

### A large component

If a component has at least seven members, take a connected subtree of seven and align good frames along its edges. Use the reverse step to $p$ to identify each good member with a label at $p$. Starting with these seven good labels $T$, force the labels of $N[T]$ using the stars at $T$. Add all further good labels found and repeat. At termination $|N[T]\setminus T|\le B$. The boundary lemma gives a star with allowed omissions.

In detail, use $e=10^{-36}$ even if $\epsilon$ is smaller. Each good frame comparison costs at most $100e$ by [the full-star gap and alignment estimates](../../a11/explicit.md). The initial paths have at most six edges, and at most 126 further alignments are needed on any path of first discoveries. The position error at each aligned good label by its reverse step to $p$ is at most $D_0=(1+\sqrt2(600+12600))e$. Forced labels have error at most $2D_0<\eta$. These positions are neighbors of $p$. Distinct labels give distinct sites and repetitions agree by separation. A forced good site has $p$ in its full star, and its reverse label agrees with the forced label since $3D_0<\sqrt2$.

### Components of size four through six

Assume every component has size at most six and take a largest one of size $m\ge4$. Its aligned labels $T$ at $p$ force the bad list $N[T]\setminus T$. Indeed any good label on that boundary would enlarge the component. In the aligned frame, adjacency of the labels agrees with physical neighboring by the gap between $\sqrt2$ and two. Let $y$ be any good neighbor in another component, which exists by the distinguished count. Its star forces 32 common neighbors with $p$, at least $33-m$ of them bad.

We bound the number of these bad sites shared with the boundary list by the [polytope overlap test](../../a48/exceptional.md). For $m=4,5,6$, the minimum of
$$
 |N[T]\setminus T|+33-m-\text{overlap bound}
$$
over the small sets tested is respectively $75,77,78$. All exceed 71.

For use here and below, the polytope has variable the doubled displacement to $y$ in the frame used for $T$. It restricts the variable to the root subspace in $[-4,4]^8$, with pairings against doubled labels at most $8/3$ on $T$ and at most 4 on the boundary. The checker counts tight boundary inequalities at vertices. To justify the tolerances, aligning at most six members gives frame error at most $500e$ and errors below $1500e$ on all forced labels. The full-star gap between $y$ and members of $T$ is at least $2/\sqrt{3/2}-2e$. This follows from the polar radius as in [the overlap estimates](../../a48/tolerance.md). Thus before doubling the corresponding pairings are at most $2/3+5000e$. Separation gives at most $1+5000e$ on boundary labels and a shared site gives at least $1-5000e$. The latter uses that it is selected by $y$. Dividing the doubled displacement by $1+20000e$ puts it in the test polytope with total slack on shared labels at most $126\cdot5\cdot20000e$.

Every tested vertex has denominator at most $10^6$. In a convex decomposition the total weight missing any required equality is below $2\cdot10^{-23}$ by the integral forms. Renormalizing the remaining weights gives a point within $10^{-20}$ of the actual doubled displacement, using diameter below 24. This proves the vertex count and permits the more precise face analysis next.

### Components of size at most three

Now take one edge in each nonsingleton component. The pair of labels at that edge forces 47 boundary positions. A component of size two gives 47 bad labels there, and a component of size three gives 46, since the third site is adjacent to at least one endpoint. A singleton forces 32 bad labels.

**Pair intersections.** Fix an edge $x_1x_2$ and apply the polytope test with $T$ its pair of labels to good neighbors outside its component. The [pair_faces check](seven.py) uses transitivity on edges. Each tested site shares at most 16 labels with this boundary. There are 12 tight sets of size at least 14 among polytope vertices, all of size 16, with pairwise intersections below 14. For each such set $H$ a vertex $u_H$ of squared norm 8 satisfies $u_H\cdot w\ge8$ at every vertex $w$ with that same tight set. Distinct $u_H$ have pairing at most 4.

Thus if a site shares at least 14 boundary labels its doubled displacement is within $10^{-9}$ of the corresponding $u_H$. Indeed the convex combination $z$ after removing positive slack as above has $u_H\cdot z\ge8$ and $\|z-u_H\|^2\le\|z\|^2-8<10^{-18}/2$, since the actual displacement has length at most $\sqrt2+e$ before doubling.

For each $H$ the checker finds a unique partner $H'$ among the 12 with $|H\cup H'|=27$. This pairing is involutive. Every vertex $w$ with tight set $J\ne H'$ and $|H\cup J|\ge27$ satisfies
$$
 u_H\cdot w\le-2,\qquad |(J\cap H')\setminus H|\le7.
$$
Suppose the boundary list from a second edge $yy'$ in another component shares at least 27 labels with the first. Each shared site is selected by at least one of $y,y'$. One of these two, say $y$, shares at least 14 and is thus close to $u_H$ in doubled coordinates. All shared labels selected by $y$ are in $H$. The partner site $y'$ must share at least 11 labels outside $H$. Its renormalized combination uses only vertices tight on those labels. At least one of the vertices must have tight set $H'$, since otherwise its doubled pairing with $y$ would be below $-1$ by the last display, contradicting the contact pairing within $10^{-7}$ of 4. The intersection bound then forces **every** vertex used to have tight set $H'$. This places $y'$ near $u_{H'}$ and bounds the shared list by 27.

For this fixed first edge, at most one edge in any other three-member component can reach overlap 27. Two such edges would meet at a site whose candidate vertex has a unique partner. The two other sites would then coincide by separation.

**Counting.** Suppose six nonsingleton components are available. Choose six, of which $a$ have size two. In each choose an edge independently and uniformly. Let $S=6\cdot46+a$ count the bad labels with multiplicity. For a fixed edge from one component the expected overlap with a random edge of a three-member component is at most $27-1/2$, since there are at least two edges in the latter. The sum of squared multiplicities is $S$ plus the sum of overlaps over ordered pairs. Cauchy and expectation give
$$
 S^2\le71\left(S+30\cdot27-\frac{5(6-a)}2\right).
$$
This fails for $0\le a\le6$. Hence there are at most five nonsingleton components.

For singleton components we use [the singleton intersection argument](strong.md), with the face check rerun here. Two lists share at most 16, and the graph joining those sharing at least nine is triangle-free. Briefly, the 32 common labels at a singleton are paired as $s,r-s$, for its label $r$ in its own frame about $p$. Sharing both would force the other singleton's pairing with $r$ to be at least $2-20e$, contrary to separation. For an overlap of nine the same vertex argument puts the other singleton at one of 12 candidate positions up to doubled error $10^{-9}$. The doubled pairing of linked sites is within $10^{-7}$ of $8/3$. Distinct candidate positions have pairing differing from $8/3$ by at least one, excluding triangles. Thus among $u$ singleton lists at most $\lfloor u^2/4\rfloor$ unordered pairs exceed overlap eight.

Choose one edge in each of $p_0$ nonsingleton components, reducing each bad list to 46, and take $u$ singleton lists. The singleton to edge overlap is at most 16 by the edge test. Cauchy gives, for $S=46p_0+32u$,
$$
 S^2\le71\left(S+27p_0(p_0-1)+32p_0u+8u(u-1)+16\lfloor u^2/4\rfloor\right).
$$
This excludes $(0,10)$. Testing $0\le p_0\le5$, $0\le u\le9$ leaves $3p_0+u\le15$. This contradicts the distinguished count. Hence the large component case always applies, giving the required stars at marked sites.

## 3. Comparing neighboring shells

Fix the stars into $Y$ constructed above. Use [the finite charts of the earlier proof](strong.md), now keeping ideal labels within $20\sqrt2$ of the start. Specifically, start at a marked site, follow selected steps at all reached marked sites, and use the frame aligned along the path of first discovery. Ignore steps exiting the ideal ball. Reached unmarked sites supply no steps. Process each new label once. By disjoint balls of radius $\sqrt2/2$ about ideal labels, the paths of first discovery including a final step have length at most $m=41^7$. The frame comparisons in §1 give positional error at most
$$
 \left(m+15000\sqrt2\binom m2\right)\eta<10^{-3}.
$$
Hence labels are consistent by both separations. Present labels mean labels reached in the fixed chart. Their good, bad and marked status is physical. An absent label need not rule out an actual packing site nearby.

At interior labels, every present root neighbor counts as a physical neighbor. Good labels have their entire root shell present and these are all their physical neighbors. Each marked label has an allowed set of absences. At a present bad site let $J$ be the set of good directions and $Z$ the absent ones. All of $N[J]$ is present by the full good stars. Hence
$$
 |R\setminus J|\le71+|Z|,\qquad J\cap N[Z]=\varnothing.
$$
If $|J|\ge7$, the boundary lemma gives $|Z|\le6$, whence $|J|\ge49$ and the site is marked. Call any present unmarked label weak. It is bad with at most six good directions.

We will exclude adjacent chart labels $p,q$ where $p$ is marked bad and $q$ is weak. Use the same coordinates on both shells after reflecting the second shell in the root $j=q-p$. Then $j$ denotes the direction toward the other site in either shell. The 32 positions in their intersection have labels
$$
 I=A[j]
$$
on either side, since reflection sends $s$ to $s-j$ for $s\in I$. Call these the rows, and positions outside $N[j]$ in either shell exterior. The two exteriors are disjoint.

We use the following conventions for **either** choice of first shell.

| First center | $Z$ | $J$ | Rows $L$ | Rows $S$ |
|---|---|---|---|---|
| marked bad $p$ | absent | good | weak or absent | marked |
| weak $q$ | good | absent | marked | weak or absent |

In both cases $Z$ and $J$ are sets of directions in the first shell. Write $Z',J'$ for the analogous sets in the opposite shell. The roles of $Z,J$ and of $L,S$ interchange on the rows. Put
$$
 X=I\cap Z=I\cap J',\qquad G=I\cap J=I\cap Z',\qquad t=|X|,\quad g=|G|.
$$
Thus $X\subseteq L$ and $G\subseteq S$. The direction $j$ belongs to neither special set in either shell. We have
$$
 |R\setminus J|\le71+|Z|,\qquad N[Z]\cap J=\varnothing
$$
in either convention. For the weak center the first inequality just bounds present positions by 71 plus the good ones.

Assume $|Z|,|Z'|\le v$ for every such pair, initially $v=6$. We shall successively decrease $v$ to two. The following rules hold.

1. For $i\in L$, $|A[i]\cap J|\le v$, and for $i\in X$ the count is zero. Indeed a row in $L\setminus X$ forms another pair with the first center. It is weak next to a marked bad site, or marked bad next to a weak site. Thus its entire shell has at most $v$ good or absent labels respectively. Those counted here are a subset, since any graph neighbor of $i$ describes a common root position. At this row the directions counted are obtained by reflection in $i$. In particular $|N[A[i]\cap J]|\le71+v$ by the shell inequalities there.
2. Likewise for $i\in S$, $|A[i]\cap J'|\le v$, with zero count on $G$. For $i\in S\setminus G$ we can also count $Z$-positions adjacent to $i$ in the first shell but outside the common rows. These are additional absences or good labels of the same kind at $i$, disjoint from the entire opposite shell. Thus
$$
 |A[i]\cap(J'\setminus I)|+|A[i]\cap Z|\le v.
$$

These rules concern chart positions, so they do not require a separate alignment of absent positions or a star at the weak site.

## 4. Lowering the two bounds simultaneously

The test **direct** in [seven.py](seven.py) excludes $|Z|=v$ for $v=6,5,4,3$, using the two rules of §3. Since either orientation is tested by the same argument this decreases both bounds. We give details of the finite exclusion.

For a set of possible columns $F$, a set of rows $P$, and a budget $b\ge0$, let $C(F,P,b)$ be the sum of the $b$ largest values of $|A[x]\cap P|$ for $x\in F$, padding with zeros if needed. If at most $b$ columns can be selected and each row $i$ needs at least $d_i$ incidences, then for **every** subset $P$ of these rows
$$
 \sum_{i\in P}d_i\le C(F,P,b). \tag{1}
$$

### First shell

Enumerate $Z$ from **small** at size $v$, and $j\notin Z$ up to reflections fixing $Z$ pointwise. Write $W=N[Z]$. The set $J$ is outside $W$ and does not contain $j$. Enumerate the exclusions $E=(I\setminus W)\setminus G$ so that $|G|\le v$ and
$$
 b=71+v-|W\cup E\cup\{j\}|\ge0.
$$
Write $F=R\setminus(W\cup N[j])$. Then $J$ consists of $G$ together with all but at most $b$ positions of $F$.

For a row $i\in I\setminus(X\cup G)$, assignment to $L$ requires at least
$$
 d_i=(|A[i]\cap(G\cup F)|-v)_+
$$
exclusions from $F$ adjacent to $i$, by rule 1. If $d_i>b$ it is forced into $S$. At $v=6$ we also test the last inequality in rule 1. Try excluding any $\min(b,|A[i]\cap F|)$ labels from $A[i]\cap F$. If the remaining neighbors in $G\cup F$ always have closed size above 77, force $i$ into $S$. This uses monotonicity of the closed size, so maximal exclusions suffice.

Start a partial set $K\subseteq S$ with $G$ and all rows forced into $S$ in this way. Branch on every other undecided row with positive $d_i$, putting it in $K$ or in a partial set $P\subseteq L\setminus X$. The remaining rows can be ignored, since we use only necessary conditions on subsets. Prune on failure of (1) with $F,P,b$ and the demands just given.

### Opposite shell

We know $Z'$ contains $G$, $N[Z']$ avoids $J'$, and $J'\cap N[j]=X$. Hence
$$
 V=N[G]\cup(N[j]\setminus X)\quad\text{is outside }J',\qquad
 F'=R\setminus(V\cup X).
$$
At most $71+v-|V|$ labels of $F'$ are excluded from $J'$. Prune whenever this budget is negative. At each branch use (1) on $K\setminus G$ with this budget and columns $F'$, requiring at least
$$
 (|A[i]\cap(F'\cup X)|-v)_+
$$
exclusions at row $i$ by rule 2. Including $G$ when computing the column sums has no effect, since $F'$ avoids $N[G]$.

At each surviving leaf apply **opposite_test**. Enumerate the full $Z'$ by adding to $G$ any subset outside $N[j]\cup N[X]$, up to size $v$ in total. For a tentative $Z'$ recompute
$$
 V=N[Z']\cup(N[j]\setminus X),\qquad F'=R\setminus(V\cup X),\qquad c=71+|Z'|-|V|.
$$
We now use the stronger demands from rule 2 on $K\setminus G$,
$$
 d'_i=(|A[i]\cap F'|+|A[i]\cap Z|-v)_+ .
$$
A completion requires $c\ge0$ and (1) on this side with budget $c$. The checker starts with all rows of $K\setminus G$ and successively deletes a row maximizing the resulting left side minus right side of (1). This is only a way to find an obstructing subset. Every subset tested gives a necessary inequality.

A failing $Z'$ can still have supersets to consider. At a partial $Z'$ one may prune the whole subtree if $c+v-|Z'|<0$ or (1) fails on $K\setminus G$ using budget $c+v-|Z'|$. Indeed this allows **all** additional exclusions from the current $F'$ up to the largest possible final budget, including any later forced by new members of $Z'$.

### Results and last deletion

The [replay](seven.log) gives the following counts. A survivor needs only one opposite completion passing the tests.

| $v$ | Choices of $Z,j,E$ | Leaves requiring the opposite test | Survivors |
|---:|---:|---:|---:|
| 6 | 295 | 56 | 0 |
| 5 | 7,167 | 4,745 | 5 |
| 4 | 13,658 | 107 | 0 |
| 3 | 9,391 | 0 | 0 |

For $v=5$ every survivor has $t=4$. But in each there is a row $i\in P$ with $|A[i]\cap Z|\ne4$. Rule 1 guarantees another pair with the very same first center and the same $Z$, with $i$ in the role of $j$. Its value of $t$ would also have to be four. This eliminates the last cases. Symmetry reductions preserve the values of $t$ used in this argument.

## 5. The final two bounds

It remains to exclude $|Z|,|Z'|\le2$. Consider $r=|L|$, with $t\le r\le32-g$. Each row has 15 neighbors among the rows and 16 exterior neighbors. The exterior incidence matrix has one zero column, one singleton per row and 60 further columns of size eight. The $32$ by $60$ matrix $M$ of these last columns satisfies
$$
 \operatorname{spec}(MM^\top)=\{120^{(1)},40^{(6)},8^{(15)},0^{(10)}\},
$$
where 120 is the constant mode. These data are verified by **spectral** and [the matrix check](../../a48/sources.py).

In the first shell at most $71+2-(33-g)=40+g$ exterior positions are outside $J$. Each row in $X$ forces its exterior singleton outside $J$. After removing those singletons the remaining at most $40+g-t$ columns must receive at least
$$
 14r+t+g(r-16)_+
$$
incidences from $L$. Indeed a row can have only two neighbors in $J$ and a row in $X$ has none, gaining two before subtracting its singleton. Each row of $G$ uses a slot in at least $(r-16)_+$ rows of $L$, since it has 15 neighbors among the other 31 rows.

If $w$ useful singleton columns and $z$ columns of $M$ are selected, the incidence sum is at most
$$
 w+zr/4+\sqrt{\frac{z(60-z)}{60}\frac{40r(32-r)}{32}} .
$$
This follows by centering both indicators and using the second squared singular value 40. We may pad with columns of $M$ to $w+z=40+g-t$ and allow any $0\le w\le r$. The same test applies to the opposite shell with $(r,t,g)$ replaced by $(32-r,g,t)$. Rational squared comparisons on the 279 parameter choices leave only $(16,0,0)$ and $(16,1,1)$.

For these last two cases use the simultaneous Cauchy estimate suggested by Astra 11. Let $d$ be the vector of the 60 column sums on $L$ minus four, so $\|d\|^2\le320$. The corresponding centered sums on $S$ are $-d$ since both shells use the same graph after reflection. Write $P,Q$ for the sets of nonsingleton columns selected in the two shells, of sizes $40-w,40-w'$ after padding. The required incidence sums give
$$
 d\cdot(\mathbf1_P-\mathbf1_Q)\ge128+3(w+w').
$$
But $|P\triangle Q|\le40+w+w'$ since there are 60 columns, and $320(40+s)<(128+3s)^2$ for $s=w+w'\ge0$. This contradicts Cauchy. Thus an interior marked bad label has no weak neighbor.

### Extent of the chart

The initial bounds of six at a pair use the two shells, selected steps to record absences, and full stars at their good labels. Three root steps from either center suffice. A decrease of $v$ uses the preceding bounds at pairs sharing one center and with the other center in a common row. The additional deletion at $v=5$ uses the same stage at a pair sharing the first center, before that deletion. It therefore costs at most one more root step. Counting even two additional steps for each of the four decreases and two for the last incidence test gives a radius of 13 steps. In the following application both initial centers are within two steps of the chart start, so the 20-step radius suffices. No rule takes a limit over enlarging charts.

## 6. Closing the selected stars

Let $A$ consist of the distinguished sites and the good neighbors of distinguished sites. It is nonempty in the case now under consideration. We show that all selected neighbors of its members also belong to $A$.

In the complete shell at a good site, a label with at least six marked graph neighbors must be marked. If one of the six is bad use the exclusion of weak neighbors. Otherwise the six and the good center give seven good labels in that site's shell. The boundary lemma and the bad degree then force it to be marked. Any 40 marked labels spread under this rule. Indeed for any nonempty remainder the average external degree is at least 16 times the marked fraction, by the [second adjacency eigenvalue bound](../../a48/README.md). With 40 marks this exceeds five. A whole closed neighborhood of 33 marks also suffices. By the graph check, 60 of the 93 other labels have eight neighbors in this closed neighborhood, so the first round brings the count to at least 93.

A distinguished good site therefore has a fully marked shell. A good neighbor of a marked bad site also has a fully marked shell, since the predecessor and the 32 common positions are marked, supplying a closed neighborhood. The same holds for a good neighbor of a good site with a fully marked shell. In each application one may start the chart at the good site. A good predecessor has all physical neighbors in its selected star, and a marked bad predecessor has no weak chart neighbors by §§3–5. Thus no reverse selection at bad sites is required.

Every good site with a fully marked shell belongs to $A$, since it is distinguished or has a marked bad neighbor. Every good member of $A$ has a fully marked shell by the preceding paragraph, and so do its good neighbors. Its bad neighbors are distinguished. A distinguished bad site has all selected neighbors marked by §§3–5, and these are either distinguished themselves or good neighbors of this distinguished site. This proves closure in $A$, giving the incomplete-star hypothesis of §1 and completing the proof.

## Replay

Run from the repository root in the project environment with assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 9 venv/bin/python sprint/a47/stars/sixholes.py
taskset -c 9 venv/bin/python sprint/a47/stars/seven.py
~~~

The logs are [sixholes.log](sixholes.log) and [seven.log](seven.log). The checkers use integer and rational arithmetic, SymPy and pplpy. They import the earlier root, reflection, overlap, face and incidence routines of [a48](../../a48/README.md), [a47](strong.py) and [the root-cell proof](../../../geometry/check_cells.py).
