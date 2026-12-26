# Explicit tolerance for the seedless result in six and seven dimensions

In [the seedless theorem](density.md) take $\epsilon_0=10^{-36}$ in the $E_6,E_7$ rows, retaining $B=36,61$ respectively and the radius $3/2$. This gives the [average star-error bound](../a11/average.md) with $c=10^{-7}$ in these rows. There is no numerical tolerance claim for the new five-dimensional degree bound.

Fix $0<\epsilon\le10^{-36}$, and call sites at distance at most $3/2$ neighbors. Use the same definitions of good and distinguished sites and the set $A$ as in the seedless theorem. This proof implements the [exact propagation argument](exceptional.md) locally at bounded error. Mark all good sites and all distinguished bad sites. **Here marks are defined independently of any frame.** We will give each marked site a star with at most three omissions at tolerance
$$
 \eta=10^5\epsilon\le10^{-31}.
$$
For $A\ne\varnothing$ we then prove the star conclusion with all selected sites in $A$. This suffices by [the explicit incomplete-star theorem](../a11/explicit.md). When $A$ is empty use the strict close-pair gap as in [the seedless theorem](density.md), which has more than enough slack for the average estimate at $c=10^{-7}$.

## 1. Four good witnesses

Use the quantitative star estimates in [the explicit theorem](../a11/explicit.md). A good site has exactly its $N$ prescribed neighbors and their distances are within $\epsilon$ of $\sqrt2$. Across a pair of neighboring good sites their orthogonal frames can be aligned, by relabeling, to operator norm error $100\epsilon$.

Take any bad site $p$ and four distinct good neighbors whose positions about $p$ agree with four distinct root labels in a common frame to error $\delta$, with their own good frames also aligned to it within $\delta$ in operator norm. We use $0\le\delta\le10^{15}\epsilon$. Then $p$ is distinguished.

Indeed, start with these good labels $T$ in the given frame. The good stars force every label in $N[T]$, the union of closed graph neighborhoods. Add the good sites thus found to $T$, repeat and stop when stable. Each newly added good site aligns along the forcing edge, with frame error at most $\delta+100N\epsilon$ since any path to a first addition has at most $N$ steps. Use the reverse step from a good site to $p$ to label its position. This gives positional error at most
$$
 D=\epsilon+\sqrt2(\delta+100N\epsilon).
$$
Every forced label has error at most $2D$. For detail, the initial reverse labels agree with the given four by root separation. At each step a forced position is within $3/2$ of $p$ and if good has a reverse step to $p$ in its full star. Its reverse label agrees with the forced label since their errors total at most $3D<10^{-16}$. Repeated labels give identical sites by separation and different labels cannot collide. Thus the construction is inductive without summing position errors at every addition.

Now $|N[T]\setminus T|\le B$. The [four-label cut](exceptional.md) gives $|N[T]|\ge N-3$, hence at least $N-3-B>b$ good neighbors at $p$. Moreover if $\delta\le500\epsilon$, then $2D<\eta$ and the construction supplies the claimed star at $p$.

## 2. A star at every marked site

A good site uses its own star. For a distinguished bad site $p$, consider connected components in its graph of good neighbors with edges given by the neighbor relation. A component of size at least four gives a connected subtree on four vertices. Aligning from the first site along up to three edges gives frame errors at most $300\epsilon$ and root positions about $p$ with errors below $500\epsilon$ by the reverse steps. These positions are distinct by separation, so §1 gives the star.

We justify that such a component exists by checking the stability of [the overlap argument](exceptional.md). Translate $p$ to zero. A good neighbor $x$ has an ideal root label $r$ in its own frame by the reverse step. It forces $d$ neighboring sites of zero within $2\epsilon$ of the $d$ labels $s$ adjacent to $r$. If another good neighbor $y$ shares such a site in its own forced list, then $\langle y,s\rangle\ge1-10\epsilon$ by separation from zero and distance at most $\sqrt2+\epsilon$ from the shared site. It cannot share both $s$ and $r-s$, since $\langle y,r\rangle\le1+10\epsilon$ by separation of $x,y$. The singleton-component count therefore applies unchanged.

For a largest component of size two or three choose one of its members adjacent to all others and align their frames to the first within $100\epsilon$. Their ideal labels $T$ about zero differ from the actual positions by at most $200\epsilon$ by the reverse steps. Graph adjacency agrees by the gap from $\sqrt2$ to two in the lattice. All labels in $N[T]$ are forced to within $400\epsilon$. Those outside $T$ are bad by connectivity.

Take a good neighbor $y$ in a different component. For each member $x$ of the first component, $u=y-x$ has length above $3/2$. Separation from the full good star at $x$ implies
$$
 \|u\|/\sqrt G\le\|u\|^2/2+\sqrt2\epsilon,\qquad
 \|u\|\ge 2/\sqrt G-2\epsilon.
$$
Thus the pairing bounds on $y$ in [the overlap test](exceptional.md) still hold to additive error $1000\epsilon$ in physical coordinates. Indeed the norms of the good neighbors are at most $\sqrt2+\epsilon$, a label position differs by at most $400\epsilon$ and separations are at least $\sqrt2$. For any shared label in $N[T]\setminus T$, the actual site is at distance at most $\sqrt2+\epsilon$ from $y$, so the pairing with its ideal label is also at least $1-1000\epsilon$.

After doubling both coordinate vectors write $e=4000\epsilon$ for the error. Divide the doubled vector representing $y$ by $1+e$. This puts it inside the same polytope, since all pairing bounds are at least two. Each shared label now has slack at most $5e$ in its bound of four. The [checker](exceptional.py) verifies every vertex denominator is at most $10^6$, so every positive vertex slack against such a bound is at least $10^{-6}$. The sum of slacks on all shared labels is at most $126\cdot5e<10^{-6}$. Some vertex therefore has zero slack on all of them. The overlap table remains valid, proving the required contradiction just as in the exact case.

## 3. Closure in the shell at a distinguished bad site

Fix one chosen star at each marked site, as in §2. Choose any marked bad site $p$ with its chosen frame as coordinates. We claim that all its selected neighbors are marked. In fact **no unmarked site can be within $500\eta$ of a root position about $p$**.

Construct a local list of labels in the shell at $p$ by first entering its chosen neighbors. For the stronger assertion, also enter one hypothesized unmarked site within $500\eta$ of an additional label. If such a site has an already listed label, it coincides with the entry by separation. Whenever a listed site is marked, use its chosen star to add every label it forces within this shell, in the coordinates obtained along its path. Process each marked label just once. The additional site, if any, is unmarked by assumption, so is never needed as a source of further labels.

Here are the error bounds and consistency of this procedure. Every reached marked site has a path from $p$ using only chosen steps between marked sites. Consecutive frames can be relabeled to differ by at most $15000\eta$ by [the quantitative comparison](../a11/explicit.md), since both star lists have at most three omissions. This holds even for an edge selected in only one direction. Initializing each label on first discovery gives paths of length at most $N+1$, including a final forced step. A further step to an exterior site in the argument below still uses at most $128$ steps. The position and frame errors are bounded by
$$
 \left(128+15000\sqrt2\binom{128}{2}\right)\eta<10^{14}\epsilon,
 \qquad 128\cdot15000\eta<10^{14}\epsilon .
$$
Thus all steps can be interpreted in the reference lattice by adding the corresponding root, and repeated labels necessarily agree. Distinct relevant labels correspond to distinct sites. Any forced site which is good has a path giving the same frame accuracy by aligning the last edge. These bounds hold inductively since the optional unmarked initial site has even smaller position error and does not force any labels.

Take $Z$ to be the unlisted positions after closure. Its size $h$ is at most three. Good labels $J$ have their full prescribed shell, so $N[Z]$ is disjoint from $J$. Every listed neighbor is within $3/2$ of $p$ and $|R\setminus J|\le B+h$. A listed label with four good graph neighbors belongs to a marked site by §1, since the four good witnesses have position and frame errors below $10^{15}\epsilon$ relative to that site. Any label with such neighbors is listed by closure.

If a listed site $q=p+j+O(10^{14}\epsilon)$ is unmarked, apply [the source incidence argument](exceptional.md), §3, to this closed list. To make explicit why every premise persists, the available sources $S$ are marked, so their chosen star steps have been processed. A missing label amongst their graph neighbors must correspond to an omission in their chosen star. Translated into the ideal shell about $q$, the occupied labels in $N[-j]$ come from the list at $p$ and $p$ itself. For the exterior count include exactly the labels reached by a chosen step from $S$ outside $N[-j]$ in this ideal shell. All counted sites are distinct and within $3/2$ of $q$ by the path bounds. Every counted good site has its frame aligned within $10^{14}\epsilon$ and its position relative to $q$ within $2\cdot10^{14}\epsilon$ of the ideal. Thus at most three counted sites can be good by §1 and at most $B$ can be bad by hypothesis. This is precisely the upper count $B+3$ in the exact incidence test. The two incompatible incidence inequalities give a contradiction. This proves both assertions of this section.

## 4. Good shells

For a good site $p$, mark the labels of its full chosen star according to their actual marked status. If three marked labels are graph neighbors of a label $j$, the site there is marked. Indeed if all three are good they and $p$ give four witnesses as in §1. They align along their edges to $p$ with frame errors at most $100\epsilon$. If one is bad, its site $s$ has a chosen star with at most three omissions. The site at $j$ is within $\sqrt2+2\epsilon$ of $s$ by the chart at $p$. By [the approximate contact estimate](../a11/explicit.md) at $s$ it is within $500\eta$ of a root position. Section 3 applies.

Thus 17 marked labels suffice to mark the whole shell, by the spectral argument in [the exact proof](exceptional.md). Every distinguished good site has that property. Every good neighbor $p$ of a marked bad site $s$ also has it. Namely the $d$ other sites in the good shell at $p$ adjacent to the label of $s$ are each within $\sqrt2+2\epsilon$ of $s$, hence marked by the same reasoning. Whenever a good shell is fully marked, any good neighbor likewise sees at least $d$ marked neighbors from the common positions, so also has a fully marked shell.

We now check membership in $A$. A good site with a fully marked shell is either distinguished itself or has a marked bad neighbor, and thus lies in $A$. All good sites in $A$ have fully marked shells by the preceding paragraph. In each such shell the bad neighbors are distinguished and the good neighbors themselves have fully marked shells. At distinguished bad sites all chosen neighbors are marked by §3, hence are distinguished or good neighbors of a distinguished site. This proves that the $N-3$ selected neighbors required at each site of $A$ belong to $A$. The explicit incomplete-star estimate at $\eta\le10^{-31}$ finishes the argument.
