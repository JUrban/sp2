# Seedless sharp density in six and seven dimensions at defect degrees 37 and 62

Consider any packing $Y$ with minimum separation $\sqrt2$. Two sites are neighbors if their distance is at most $3/2$. For a chosen $0\le\epsilon\le10^{-36}$, call a site $p$ **good** if in some orthogonal frame every root $r$ in the indicated system has a distinct site within $\epsilon$ of $p+r$. All other sites are **bad**. Use roots of squared length two. Write $N$ for the number of roots and $d$ for the degree in the root graph (adjacency at inner product one).

**Theorem.** If each bad site has at most $B$ bad neighbors, the following sharp upper number densities hold. No good site is assumed to exist. Periodic equality forces the root lattice up to isometry. The [average error conclusion](../../a11/average.md) holds with $c=10^{-7}$, including all sites of $Y$.

| System | $N$ | $d$ | $B$ | Sharp density | $a$ | $b$ |
|---|---:|---:|---:|---:|---:|---:|
| $E_6$ | 72 | 20 | **37** | $1/\sqrt3$ | 21 | 8 |
| $E_7$ | 126 | 32 | **62** | $1/\sqrt2$ | 23 | 20 |

This strengthens the [earlier degree conditions](../../a48/density.md) by one. The optimal degree thresholds for density remain open. The proof uses the earlier Fourier bound, alignment estimates, and methods of counting forced contacts. The new steps handle cuts with four exceptional vertices and use the counting estimates from both ends of a contact.

## 1. Reduction and finite graph facts

Call a site distinguished if good with more than $a$ good neighbors or bad with more than $b$ good neighbors. If there are no distinguished sites, the [mixed pair count](../../a48/density.md) gives, up to surface-order error, at most
$$
 B+b+(N-B-b)b/(N-a+b)
$$
ordered neighbor pairs per site. This is $2871/59$ or $10966/123$, below 49 or 92. Thus [the close-pair Fourier bound](../../a48/low.md) gives a strict density gap, also sufficient for the average estimate since the error is capped at one.

Otherwise take $A$ to consist of the distinguished sites and the good neighbors of distinguished sites. It suffices to obtain, throughout $A$, stars with at least $N-4$ selected neighbors in $A$ at tolerance
$$
 \eta=10^{-31}.
$$
Indeed the [explicit incomplete-star theorem](../../a11/explicit.md) allows four or five omissions respectively and applies to the whole packing. It also supplies the average inequality as in [the average proof](../../a11/average.md). The root lattices have no bad sites, giving attainment.

Write $R$ for the root set, $N[T]$ for the union of closed graph neighborhoods of $T\subseteq R$, and $N[j]$ for the closed neighborhood of $j$. Three facts are needed.

1. If $|T|\ge5$ and $|N[T]\setminus T|\le B$, then $|R\setminus N[T]|\le4$.
2. If $|Z|=4$ and $|N[Z]|\le B+4$, then $Z$ is a clique and $|N[Z]|=B+4$. For each $j\in N[Z]\setminus Z$ put
   $$
   t_j=|N[j]\cap Z|,\qquad g_j=|N[j]\setminus N[Z]|.
   $$
   Then $g_j\ge4$. Exactly one such $j$ has $t_j=g_j=4$, and at most four have $t_j=4$.
3. Starting with any closed neighborhood marked, repeatedly marking labels with at least four marked graph neighbors reaches the entire graph. The same holds starting with any $a+1$ marks. For the latter use the [second adjacency eigenvalue bound](../../a48/README.md) of $d/2$. If $L$ is the nonempty set left over, its average external degree is at least $(d/2)(1-|L|/N)\ge d(a+1)/(2N)>3$.

See [strong.py](strong.py) and [the output](strong.log). For fact 1 choose a subset on each side $T,R\setminus N[T]$. Each side of size at least five contains a triple of external boundary larger than $B$, a quadruple with boundary larger than $B$ and no such triple, or a quintuple all of whose triples and quadruples have smaller or equal boundary. The checker enumerates those possibilities, allowing supersets of the last family. Transitivity places a member of the chosen first subset at a fixed root. For each pair the [disjoint-path certificate](../../a48/README.md) gives at least $B+1$ distinct boundary vertices. The numbers of certificates are 22,283 and 52,440 respectively. Fact 2 is checked on all quadruples through one root. The first claim of fact 3 takes three rounds in both graphs.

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

If the largest component has size two, use the pair row and at least $d-1$ bad labels from another component. This suffices in dimension six. In dimension seven it suffices if a singleton exists, giving $d$ bad labels. Otherwise choose five pair components. Each forces 47 bad labels, and the lists of two components intersect in at most $2\cdot16=32$ because either member of the second can be used as $y$. Cauchy applied to the multiplicities on at most 62 bad labels contradicts
$$
 (5\cdot47)^2\le62(5\cdot47+20\cdot32).
$$

**Singletons.** Choose $k=b+1$ good neighbors, with respective ideal reverse labels $r_i$ at $p$ in their own frames, each of norm $\sqrt2$. Write $t_{ij}=r_i\cdot r_j/2$ and $\alpha=(n-4)/(n+2)$. For $i\ne j$ the good-star gap gives $t_{ij}\le\alpha+10e$. Each forces $d$ bad labels about $p$. Write $m_{ij}$ for the overlap and $\Delta_{ij}=d/2-m_{ij}$.

At $r_i$ the $d$ ideal common labels are $r_i/2\pm u$ in $d/2$ pairs. The vectors $u$ are perpendicular to $r_i$ and, with one sign taken per pair,
$$
 \sum uu^\top=\frac{3d}{4(n-1)}I\quad\text{on } r_i^\perp .
$$
The checker verifies this on spanning roots after projecting off the axial direction. Any shared label $s$ has $r_j\cdot s\ge1-10e$ since its actual position is within $2e$ and it is a chosen neighbor of the other good site. Thus at most one label of each pair is shared. Applying the moment identity to the transverse part of $r_j$ gives
$$
 m_{ij}(1-t_{ij}-10e)^2\le\frac{3d}{2(n-1)}(1-t_{ij}^2).
$$
Hence $m_{ij}\le C(1+t_{ij})/(1-t_{ij})+10^{-6}$ with $C=6,8$. In particular
$$
 \Delta_{ij}\ge D_0(\alpha-t_{ij})/(1-t_{ij})-10^{-6}
$$
where $D_0=16,24$ respectively. Cauchy on the list multiplicities requires the **ordered** deficit to satisfy
$$
 \sum_{i\ne j}\Delta_{ij}\le kd+k(k-1)d/2-(kd)^2/B .
$$
The right sides are $900/37,3360/31$.

In six dimensions all $t_{ij}\ge-0.715$. Otherwise that pair has integer overlap zero by the bound above. For the other seven indices $l$, Cauchy on the sum of their unit vectors gives
$$
 \sum_l(2\alpha-t_{il}-t_{jl})
 \ge14\alpha-\sqrt{(2+2t_{ij})7(1+6(\alpha+10e))}
 >3.5-3.16 .
$$
Using $\Delta_{ij}\ge 8(\alpha-t_{ij})-10^{-6}$ in this dimension, the unordered deficit already exceeds $10+8(3.5-3.16)-14\cdot10^{-6}>450/37$.

Consequently $\Delta_{ij}\ge\gamma(\alpha-t_{ij})^2-10^{-6}$ with $\gamma=9.65,8.9$. Indeed for $t_{ij}\le\alpha$ use $(\alpha-t_{ij})(1-t_{ij})\le0.965\cdot1.715$ or $(4/3)2$ respectively. Otherwise use $\Delta_{ij}\ge0$. The matrix $(t_{ij}-\alpha)$ has trace $k(1-\alpha)$ and at most $n$ positive eigenvalues, since it is a Gram matrix minus a positive semidefinite matrix. Cauchy on the positive eigenvalues gives
$$
 \sum_{i\ne j}(\alpha-t_{ij})^2\ge(1-\alpha)^2(k^2/n-k).
$$
After multiplication by $\gamma$ and subtraction of $k(k-1)10^{-6}$ this exceeds the deficit ceiling in each dimension. This excludes the last case and proves the star claim.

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

### Four omissions

If $h=4$, fact 2 gives $J=R\setminus N[Z]$. Thus $q$ has at least four good neighbors shared with $p$, forcing $|T|=4$. Conversely, if $|T|=4$, fact 2 gives $|N[T]|=B+4$. Since the budget of bad labels at $q$ is exhausted, its present shell is exactly $N[T]$. The bad direction pointing to $p$ has at least four graph neighbors outside $N[T]$. These are absent positions in the shell at $p$ as well, so $h=4$ and all four absences at $p$ are shared with $q$. Thus only the unique $j$ with $t_j=g_j=4$ from fact 2 can be unmarked in this case.

In fact the case is impossible. Among the $d$ common root positions for $p,q$, exactly four are absent, four are good, and the remaining $d-8$ are marked bad since at most one label in the shell of $p$ can be present and unmarked. Applying the same reasoning with each such marked bad site in place of $p$, it must be adjacent to all four members of $T$ in the shell at $q$. There are at most four common graph neighbors of $T$, fewer than $d-8$. This contradiction proves that whenever a marked bad site has a present unmarked root neighbor, it has at most three omissions, and that neighbor has at most three good labels in its shell.

### Counting incidences for at most three omissions

We now have $h\le3$ and $|T|\le3$. As in [the earlier source argument](../../a48/exceptional.md), split the $d$ graph neighbors of $j$ at $p$ into $S$ consisting of good labels and labels with at least four good graph neighbors, and the remainder $L$. Every member of $S$ is present and marked. Indeed the four-good-neighbor case is forced present by a good neighbor and a weak site with four good contacts was just ruled out next to $p$. Write
$$
 k=|S|,\quad l=d-k,\quad g=|J\cap S|\le3,\quad t=|Z\cap L|\le h,\quad v=d/2-3.
$$
Each of these $d$ rows has $d/2-1$ neighbors among the rows and $d/2$ among exterior positions outside $N[j]$. At $q$ one gets the same incidence matrix by reflecting in $j$, sending $j$ to $-j$ and each row $s$ to $s-j$. The exterior positions at the two sites need not coincide. The matrix has a zero column, one singleton per row, and a remaining matrix $M$ with 30 or 60 columns of constant sum 6 or 8 respectively.

At $p$, at most $e'=B+h-(d+1)+g$ exterior positions are outside $J$. They receive at least
$$
 v l+3t+g(l-d/2)_+
 \tag{1}
$$
incidences from $L$. Each such row has at most three good neighbors and an absent row has none. Each good row uses a good-neighbor slot at no fewer than $(l-d/2)_+$ rows in $L$.

At $q$, at least $d+1-t$ positions of $N[-j]$ are present, including $p$. There are at most $B+3$ present positions in all. Each good row forces its exterior singleton. After excluding these singletons, at most $c=B+2-d+t-g$ exterior positions are present and they receive at least
$$
 v k+2g+t(k-d/2)_+
 \tag{2}
$$
incidences from $S$. Indeed a marked bad source has at most three omissions because it is adjacent to the unmarked $q$. A good source has none, gaining three before removal of its singleton. Each absent row consumes one omission at no fewer than $(k-d/2)_+$ source rows.

In seven dimensions the [same spectral test](../../a48/exceptional.md) excludes (1) and (2) holding simultaneously. For $r$ rows, $w$ singleton columns and $z$ columns of $M$ the sum is at most
$$
 w+zr/4+\sqrt{\frac{z(60-z)}{60}\frac{40r(32-r)}{32}} .
$$
Here 40 is the second eigenvalue of $MM^\top$ after removing the constant mode, and the estimate is Cauchy after centering. The checker allows $0\le w\le r$ and $w+z=e'$ or $c$, since nonnegative columns can be added up to these counts. The rational squared-gap tests exclude all 1,220 parameter choices.

### Six dimensions and the reverse count

In six dimensions take each subset $L$ of the 20 rows. Compute the column sums on $L$ and the complementary sums on $S$, including the singleton columns. For given $g,h,t,k$ use the largest $e'$ or $c$ entries on the respective sides, allowing all $k$ singletons even in (2). If $h-t\ge2$ then $43-g\le B+h$, since the union of $N[j]$ with the closed neighborhoods of any two exterior absent labels has size at least 43 by direct enumeration and contains at most $g$ good labels.

The $2^{20}$ subsets give 945 distinct sorted profiles and only 27 parameter tuples can pass both incidence tests. In all survivors
$$
 g\le2,\qquad k\ge9,\qquad t=3\implies g=2,\ k\ge10 .
 \tag{3}
$$

To exclude $2\le |T|\le3$ enumerate $T$ in the shell of $q$ and the direction $i$ there pointing to $p$. Put
$$
 W=N[T],\qquad V=W\cup N[i].
$$
Every member of $W$ is present, and $|W|\le B+|T|$. Exactly $t$ members of $N[i]$ are absent, necessarily outside $W$. Therefore at most $B+|T|-|V|+t$ positions outside $V$ are present. Try every set $D$ of that size outside $V$, allowing supersets of the actual present labels. A necessary condition for a row $s\in N[i]\setminus\{i\}$ to be a marked source is
$$
 |N[s]\setminus(V\cup D)|\le3 .
$$
Indeed the absent positions counted there are also omissions in the shell of that source. This test even ignores absences inside $V$. For every candidate with $g=|T\cap N[i]|$ and the chosen $t$, the number of eligible rows is less than the least surviving $k$ for those $g,t$. See the exterior tests in [the checker](strong.py), which fix one root of $T$ and use only root reflections stabilizing the required labels.

We are left with $|T|\le1$. In particular $g\le1$ and the column budget $c$ at $q$ drops to $B-d+t-g$. Apply (3) again with **each marked bad source as the starting site** and the same unmarked neighbor $q$. In that application there is at most one shared good neighbor since $|T|\le1$. So at most two of the source's omissions affect the shell of $q$. Thus (2) improves to
$$
 8k+g+t(k-10)_+ .
$$
The same profile test with the smaller budget and this demand excludes every parameter choice. This completes bad-site propagation.

## 5. Good shells and membership in the selected subset

At a good site, a label with at least four marked graph neighbors must be marked. If one of the four is bad use §4. Otherwise the four and the good center are five good witnesses. Thus fact 3 marks the whole shell of a distinguished good site. Every good neighbor of a marked bad site also has a fully marked shell, since the predecessor and the $d$ common labels are marked by §4, giving a closed graph neighborhood. Similarly, any good neighbor of a good site with a fully marked shell itself has a fully marked shell. All neighbors within $3/2$ of a good site are precisely those in its chosen star.

For clarity about chart extent, §4 uses only the starting label, its shell, the shell of $q$ and those of neighbors used as sources. The four-omission test for a marked site uses at most three root steps about it. The preliminary incidence test applies that test to sources one step away, and the reverse count invokes the preliminary test one further step away. Thus five steps about the starting label suffice. In the good-shell argument one may start the chart at the good site, process one neighboring predecessor and apply §4 at most two steps from the start. All positions used are inside the ten-step radius of §3. Propagation inside a shell changes which labels are known to be marked and requires no further enlargement of this radius.

A good site with a fully marked shell belongs to $A$, since it is distinguished or has a marked bad neighbor. Every good member of $A$ has a fully marked shell by the preceding argument. Its good neighbors do also, and its bad neighbors are distinguished. At a distinguished bad site, every chosen neighbor is marked by §4 and hence distinguished or a good neighbor of a distinguished site. Therefore all chosen neighbors of members of $A$ belong to $A$. This proves the claimed hypothesis of the explicit incomplete-star theorem.

## Replay

From the repository root with assertions enabled, run

~~~sh
taskset -c 9 venv/bin/python sprint/a47/stars/strong.py
~~~

The checker imports the Cartesian root, incidence matrix, path and polyhedral routines of [a48](../../a48/README.md), using SymPy and pplpy. [Our audit](README.md) covers the earlier Fourier and propagation arguments. The proof here gives a sufficient condition for sharp density. It does not assert unrestricted optimality or force arbitrary packings under the hypothesis to be lattices.
