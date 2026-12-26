# An explicit tolerance for 35 prescribed neighbors in dimension five

Use separation $\sqrt2$, lattice $D_5=\{z\in\mathbb Z^5:\sum z_i\text{ even}\}$, roots $R=\{\pm e_i\pm e_j:i<j\}$, and the graph joining roots of pairing one.

**Theorem.** Take $\epsilon=10^{-2400}$. Let $A$ be a nonempty subset of a packing $Y$ in dimension five. At each $p\in A$ choose an orthogonal frame and prescribe at least 35 of the 40 roots in this frame, each with a distinct site of $A$ within $\epsilon$ of the indicated position. Then at each $p\in A$ every member of $A$ within 100 has a distinct lattice label in this frame with position error below $10^{-65}$. Also every point of space is within three of $A$.

Suppose further that every member of $Y\setminus A$ has at least **17** members of $A$ within $\sqrt2+\epsilon$. Then for every ball $B$ of radius $L\ge1$,
$$
 \#(Y\cap B)+10^{-7}\sum_{p\in Y\cap B} b_Y(p)
 \le \operatorname{vol}(B)/2+O(L^4),
$$
uniformly, with $b_Y$ the [capped full-star error](../average.md). In particular the sharp density bound and periodic uniqueness hold. Taking $Y=A$ needs only the 35-neighbor condition.

This quantifies [a48's 35/17 result](../../a48/outside.md), following the [exact alignment argument](../../a48/align5.md) and [two-scale comparison](../../a48/arbitrary.md). The conclusion on density with arbitrary additional sites remains open. The example in the 35/17 result makes 17 sharp for exact lattice containment at zero tolerance.

## 1. Near contacts at a prescribed star

Use any $\epsilon\le\rho\le10^{-230}$ and put $\sigma=10^{20}\sqrt\rho$. At any member of $A$, call a site other than the center exceptional at this scale if its displacement $y$ satisfies
$$
 \|y\|\le\sqrt2+2\rho,\qquad \operatorname{dist}(y,R)>\sigma
$$
in the chosen coordinates. There are at most three such sites. If three occur then all five omissions are needed and they have no common graph neighbor.

Here are independent checks of this claim in [contacts.py](contacts.py). Write $w=y/(1+5\rho)$. Its squared norm is at least $2-20\rho$. An exceptional site is distinct from every selected site, so at each prescribed root $r$,
$$
 y\cdot r\le\|y\|^2/2+\sqrt2\epsilon\le1+3\sqrt2\rho+2\rho^2<1+5\rho.
$$
The strict violation set $D=\{r:w\cdot r>1\}$ is contained in the omissions.

Sort the coordinates of $w$ by signed permutation into $2\ge w_1\ge\cdots\ge w_5\ge0$. In this chamber each positive root has nonnegative prefix sums. The pairing with $w$ is a nonnegative linear combination of those prefix sums, using successive coordinate differences and the last coordinate. Thus $D$ is upward closed in the componentwise order on prefix sums. Every such set through size five is obtained by adding maximal remaining elements successively. On the bounded chamber impose pairing at most one with each maximal remaining positive root and at least one with each minimal element of $D$. Compute vertices by intersecting all independent five-tuples of bounding hyperplanes, rejecting infeasible solutions. Skip sets where some required strict pairing cannot occur.

The [enumeration](contacts.log) visits ten sets. Every surviving vertex has norm at most five, and $f(v)=\|v\|^2-2$ is zero or has magnitude at least $10^{-3}$. If there is no vertex with $f>0$, all zero-value vertices are roots. In this case a convex decomposition of $w$ has mean
$$
 \mathbb E\,[ -f(v)+\|v-w\|^2]=2-\|w\|^2\le20\rho.
$$
Some vertex is therefore a root within $\sqrt{20\rho}$, contradicting exceptionality.

In the remaining six chambers form $W$ from the vertices of nonnegative $f$ and the interpolations along pairs of opposite signs where the linear interpolation of $f$ vanishes. The convex hull of $W$ contains every convex combination of vertices with nonnegative average $f$. Indeed the barycentric simplex cut by that inequality has vertices among the old vertices and the cut points on edges. The decomposition of $w$ has average $f\ge-20\rho$ and can be repaired, if necessary, by mixing in weight at most $20000\rho$ of a positive vertex. This gives $z\in\operatorname{conv}(W)$ with $\|z-y\|<10^6\rho$.

Unfold all signed permutations and pool the lists for each violation set in the original coordinates. Every list point has common coordinate denominator at most 20. In a convex representation of $z$, let $u$ be the weight outside the roots. Then
$$
 u\ge10^{-4}\sigma .
$$
Indeed, if $u<1/2$ let $m$ be the largest weight on a single root after combining equal terms. The variance of the combination is at least $(1-u)(1-u-m)$ by root separation. It is at most $25u+10^7\rho$ by the norm bounds. Thus $1-m\le51u+2\cdot10^7\rho$ and $y$ is within $10(1-m)+10^6\rho$ of that root.

Disallow a pair of sets when all cross pairings on the pooled lists are at least one, and those between two nonroots strictly exceed one. The latter gap is at least $1/400$ by denominators. Thus the comparison points would satisfy
$$
 z\cdot z'\ge1+10^{-8}\sigma^2/400>1+10^8\rho.
$$
This contradicts $y\cdot y'\le1+6\rho$ from separation and the approximation of $y,y'$.

The checker disallows all repeats and groups the sets by every five-set containing them. Among 57,160 five-sets with candidates it finds 480 triples of pairwise allowed sets. Each triple uses all five labels, precludes a common graph neighbor of the omissions and excludes a fourth candidate. Enlargement to five arbitrary omissions covers smaller budgets.

## 2. Comparing frames without a reverse selection

Use two successive pairs of scales as follows.

| Pair | Initial $\rho_1$ | $\sigma_1$ | Enlarged $\rho_2$ | $\sigma_2$ |
|---|---:|---:|---:|---:|
| I | $10^{-2400}$ | $10^{-1180}$ | $10^{-1160}$ | $10^{-560}$ |
| II | $10^{-540}$ | $10^{-250}$ | $10^{-230}$ | $10^{-95}$ |

At either pair consider $p=0,q\in A$ with $p\in A$ and $\|q-r\|\le\rho_1$ for some $r\in R$ in the frame of $p$. Neither endpoint needs to have selected the other. Write $S$ for the root system at $q$ in physical coordinates. We prove one of the following.

* There is an orthogonal map $U$ carrying $S$ to $R$ with $\|U-I\|\le10^6\sigma_2$ in operator norm.
* There is such a small map for which $R$ and $US$ share precisely a coordinate $D_4$ containing $r$. Both ends have at least three omissions among the four exterior graph neighbors of their respective step, $r$ at $p$ and $-U^{-1}r$ at $q$.

At scale $i$ match every pair of roots from $R,S$ within $10\sigma_i$ of each other. These are one-to-one partial matches, with equal Gram matrices by integrality. There exists an orthogonal map $U_i$ sending every such matched root of $S$ to its partner, with
$$
 \|U_i-I\|\le10^6\sigma_i.
$$
Indeed a basis of matched roots has Gram determinant at least one and trace at most ten, giving least singular value at least $1/100$. The isometry of this span differs from the identity by at most $3000\sigma_i$ by expansion in the basis. Send an orthonormal basis successively to its images by rotations fixing the preceding images. The change in operator norm at each step is at most the distance of the current vector to its intended image, allowing also the one-dimensional sign change. The accumulated bound after $j$ steps is at most $(2^j-1)3000\sigma_i$. An empty match list allows the identity map.

Write $H_i=R\cap U_i S$, closed under reflections by its members. Suppose first $r\notin H_1$. Then the reverse step is exceptional at $q$ at scale 1. At least seven graph neighbors $s$ of $r$ are selected at $p$. Their sites have displacements within $2\rho_1$ of $s-r$ at $q$. All but at most two of these match roots at $q$, so $H_1$ contains at least five neighbors $r-s$ of $r$.

If instead $r\in H_1$, take $s_0=-U_1^{-1}r$. Then $\|s_0+r\|\le2\cdot10^6\sigma_1<\rho_2/10$, so $U_2s_0=-r$. We use $H_2$. Common graph neighbors around $r$ come in pairs $s,r-s$. If fewer than six are common, at least eight directions in each of the two systems around $r$ are noncommon. At least three of these are selected at each end, using negatives at $q$. Each such selection gives an exceptional site at the opposite end at scale 2. Indeed at $q$ the displacement from a selection $s$ at $p$ is within $2\rho_1$ of $s-r$, whose distance from $S$ exceeds $10\sigma_2$ since $s-r\notin H_2$. At $p$ a selection $t$ at $q$ adjacent to $s_0$ gives displacement within $2\rho_1+2\cdot10^6\sigma_1$ of $t-s_0\in S$, whose $U_2$-image lies outside $R$. These errors are below $\rho_2$, so both assertions of exceptionality hold. Hence exactly eight directions are noncommon on each side, all five omissions at either end are adjacent to the step, and there are three exceptional sites at either end. This contradicts §1. Thus $H_2$ contains at least six neighbors of $r$.

### Applying the exact classification

Use $U=U_1,H=H_1$ in the first case and $U=U_2,H=H_2$ in the second. The hypotheses of [the exact finite classification](../../a48/align5.md) now hold for $R,US,r$. The [independent check](frames.py) closes the five- or six-sets under negatives and differences that are roots. This suffices since the intersection has both properties. The possibilities are full agreement, a coordinate $D_3$ and disjoint root forcing agreement, a four-clique or a coordinate $D_4$.

* In the four-clique disagreement the second system is the reflection of the first across the hyperplane with normal $(1,1,1,1,1)$ up to signed permutation. All positive conflict distances below $\sqrt2$ have squares in $[1/25,49/25]$ in the corrected configuration with $q$ at $r$. Actual errors in these distances are at most $10^7\sigma_2$, preserving both strict inequalities. Thus no such pair can occur even allowing repeated physical sites. For $r=e_1-e_2$ the [conflict test](frames.log) gives a matching of size 12, exceeding the total omission budget. For $r=e_1+e_2$ there are three forced column omissions and any five column omissions respecting these leave at least eight rows requiring omission. These cases exhaust the steps by permutation and global negation.
* In the $D_4$ disagreement take that subsystem on the first four coordinates. By the exact classification the exterior roots are disjoint between the systems and in the opposite coordinates have form $(u,\pm1)$ for $u$ having four entries $\pm1/2$. Each such contact forces four omissions in the other system since its ideal distances to those roots equal one, with actual errors below $10^7\sigma_2$. Two distinct exterior contacts of that system force at least six omissions, by the sign pattern argument in the exact proof. Here the contacts compared at $q$ are the reverse and the displacements $s-r$ of the selected adjacent labels at $p$, in corrected coordinates to the stated error. If $r$ is exterior, at most six of the twelve labels $s-r$ can be in $H$. This gives the reverse and at least one more exterior contact, impossible. Hence $r$ is common. At most one of the four adjacent exterior directions is selected at either end, by the same comparisons and their reverses. This proves the second alternative.

### Removing the remaining disagreement

For a fixed frame and its omissions there are at most three root directions allowing the second alternative. The [check](frames.py) takes each root and each unused coordinate, finds the four adjacent exterior directions, and counts all five-sets containing any triple of them. Across all $\binom{40}5$ five-sets the maximum number of directions is three. Enlarging smaller sets is harmless.

Apply pair I across a selected edge from $p$ to $q$. In the second alternative, of the eight common $D_4$ neighbors of $r$ at least six are selected at $p$, since three omissions are already exterior. Take their six sites. Each gives a comparison of pair II at $p$ and at $q$, with respective directions $s$ and $U^{-1}(s-r)$. Indeed the latter displacement error is at most $2\epsilon+2\cdot10^6\sigma_2$ using $\sigma_2$ of pair I, below $10^{-540}$. The six directions are distinct at each source. At each source at most two of the six comparisons can give the second alternative, since the original edge already consumes one possible direction in that frame. Some intermediate site thus gives agreement with both. This step uses pair II for positions which were possibly **not selected** at $q$. Composing the two small orthogonal maps proves that along every selected edge the frames can be relabeled to differ in operator norm by at most
$$
 \alpha=10^{-88}.
$$

## 3. Comparing nearby anchors

Follow all selected paths of length at most $D_0=10^7$ from an anchor $p\in A$. Relabel frames along each path and assign ideal lattice steps in the initial frame. Each resulting position and frame has error below $10^{-73}$, by $D_0\epsilon+\sqrt2\binom{D_0}2\alpha$ and $D_0\alpha$ respectively. Separation in both sets implies that paths have equal ideal endpoints exactly when they have equal actual endpoints. Let $T_j$ be the set of labels reached by depth $j$.

Every ideal lattice position within 2600 of the anchor is in or adjacent to $T_M$, $M=4\cdot10^6$. Indeed for an integral displacement of squared norm at least four there are six or more roots with pairing above one, as in [the exact proof](../../a48/align5.md). At least one of these is selected, decreasing the squared distance to the target by at least two. The assertion follows by iteration since $2600^2/2<M$. Consequently every point of space lies within three of $A$. Otherwise a point at distance three exists by continuity and nonemptiness. Its nearest anchor gives a chart with an ideal lattice point within $\sqrt{5/4}$ of the given point by the lattice covering radius, hence an actual reached site at distance strictly below three.

Take two anchors at distance at most 100. In either chart the ideal positions within 2500 of the first anchor number at least $\operatorname{vol}(B_{2498})/2$, using the covering radius and cell volume two. A position $z$ among these absent from $T_{M+3}$ is adjacent to a site in $T_M$. This site selects at least eight graph neighbors in the shell about $z$, since $z$ itself is missing. In particular there are two adjacent shell sites in $T_{M+1}$. Each of these selects at least eight shell neighbors, and the two lists overlap in at most five by [the graph check](frames.py). Thus $z$ has at least 11 neighbors in $T_{M+2}$. Each such neighbor can account for at most five absences.

Counting incidences, each chart therefore supplies at least $(11/16)\operatorname{vol}(B_{2498})/2$ sites within 2503 of the first anchor. The charts share a reached site since
$$
 \frac{11}{16}\left(\frac{2498}{2504}\right)^5
 > \frac{105}{16\pi^2}=\frac{7}{2\operatorname{vol}(B_1)}.
$$
Indeed the integral of $\sum_{a\in A}(1-\|x-a\|^2)_+\le1$ on the ball of radius 2504 bounds the number inside 2503 by the right coefficient times $\operatorname{vol}(B_{2504})$. The pointwise inequality follows by expanding the sum of squared pairwise distances of the contributing sites, as in [the earlier chart proof](../../a48/cross.md).

Comparing the two paths to the common site gives frame error at most $2\cdot10^{-73}$ after relabeling, and so the second anchor lies within $2(1+2604)10^{-73}<10^{-65}$ of a lattice label in the first chart. Relabelings preserve the full lattice generated by the roots. Doing this for every member of $A$ within 100 of the first anchor gives distinct labels by separation.

## 4. A quantitative form of the 17-contact criterion

Set $\delta=10^{-65}$. Take an outside site $y$ and the 17 contacts in $A$, using a single chart for these contacts. For their distinct lattice labels $a_0,\ldots,a_{16}$,
$$
 |\|y-a_i\|^2-2|\le10\delta .
$$
We show that $y$ is within $10^{-27}$ of a lattice label in that chart.

Translate by $a_0$, writing $x=y-a_0$, $b_i=a_i-a_0$. Every $b_i$ has norm below three. The equations
$$
 b_i\cdot t=\|b_i\|^2/2
$$
have integral coefficients and right sides, and residual at most $10\delta$ at $x$. Take a basis of the $b_i$ as rows of a matrix $C$ and write $c$ for its right side. The Gram determinant $D=\det(CC^\top)$ is a positive integer at most $9^5$ by Hadamard. The trace is at most 45, so the least positive singular value of $C$ is at least $45^{-2}$ by the determinant bound. Hence the orthogonal projection $x'$ of $x$ onto $Ct=c$ has $\|x'-x\|<10^6\delta$. Its component in the row span is $z=C^\top(CC^\top)^{-1}c$, with denominator dividing $D$. Every remaining equation at $x'$ has residual with denominator dividing $D$ and magnitude below $10^7\delta<1/D$, hence zero.

Now $\|z\|^2$ has denominator dividing $D^2$ and $\|z\|^2\le\|x'\|^2\le2+10^7\delta$. Thus $\|z\|^2\le2$. If the row span is full, $x'=z$ and the same rational gap gives $\|z\|^2=2$. Otherwise keep $z$ fixed and change the orthogonal component of $x'$ to length $\sqrt{2-\|z\|^2}$ along the same direction, taking an arbitrary orthogonal unit vector if necessary. This changes $x'$ by at most $\sqrt{10^7\delta}$ since $|\|x'\|^2-2|<10^7\delta$. In either case we have an exact solution of squared norm two within $10^{-27}$ of $x$. Adding $a_0$ gives a point at distance exactly $\sqrt2$ from all 17 labels. It belongs to the lattice by [the parity lemma](../../a48/outside.md).

For any ball of radius four centered at a site of $Y$, choose an anchor in $A$ within three of the center. All contacts used above lie within 100 of that anchor. Each site of the ball has a label in this chart to error below $10^{-27}$, distinct by separation. Translating by the center's label gives the charts required in [the local volume estimate](../volume.md). There are no too-close pairs. Applying that estimate and [the mean-error argument](../average.md) proves the theorem.
