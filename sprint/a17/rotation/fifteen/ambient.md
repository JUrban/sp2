# An ambient half-grid on one four-space in fifteen dimensions

**Theorem.** In the [perturbation theorem for independent Hadamard blocks](README.md), take the smaller tolerance $1/1008$. In one four-space, the nominal shifts need only be half-integral in a fixed ambient frame $A$ such that each layer frame relative to $A$ is half-integral. The ambient frame need not occur among the layers. Require the perturbation bound in $A$ as well as in all layer frames.

Thus with ten common internal axes and one such four-space, **all nominal shifts may be chosen freely on the same ambient half-grid**. In particular every layer may then be independently perturbed by an arbitrary vector of Euclidean norm at most $1/1008$. The sharp upper number density remains eight. The hypothesis on the other ten directions also permits [additional varying blocks](README.md) with their original compatibility condition on nominal shifts.

Use the notation of the linked proof and suppose nine layers have span strictly below $1/2$. In the ambient four-space the only possibilities besides $A$ are two frames $B,C$, by [the sign-line description](../blocks.md#2-classification-by-loss). Call the layers with frames other than $A$ outsiders. Put $b$ equal to their number. For each layer let $\sigma$ be the sum of its doubled nominal coordinates in $A$, reduced modulo two. Put $\delta=1/504$, the bound on absolute perturbation differences per coordinate.

## 1. Charges and mismatches

In all other blocks use the bits and charges of [the original proof](README.md#1-distances-and-the-effect-of-complementary-lifts). In the ambient block use the following classes.

* Keep all layers using $A$ in one class, with their ordinary four bits.
* Split each of $B,C$ into its two values of $\sigma$. Within each resulting class subtract one of its nominal shifts and use the four bits in its own frame. These doubled differences are integral with even sum. Indeed a doubled difference in $A$ with even sum transforms under a half-sign matrix to an integer vector, whose squared norm and hence sum are even.

Within each class use Hamming distance. Between different classes with equal $\sigma$ charge two, using the usual two complementary lifts in either frame of that pair. Between different classes with differing $\sigma$ charge **one** and call this pair a mismatch. Let $p$ count mismatches.

On a mismatch involving $A$, use the lift in $A$ having one differing bit, available since both lifts have odd weight and are complementary. On a mismatch between outsiders the nominal residual can be taken to have four components of absolute size $1/4$. In fact the doubled difference has half-odd-integral coordinates in either outsider's frame, by the matrix formula. Round there holding the other endpoint fixed in this block.

Summing the charges gives $K$. Its parity contribution from the ambient block is the difference of the two $\sigma$ bits. Append a fifteenth bit equal to $\sigma$ plus the parity of the ordinary bits outside the ambient block, modulo two. Hence the extended charge $K'$ is even on every pair.

For clarity, $K\ge7$ still holds even on the pairs with quarters. For fixed choices of lifts let $h$ count differing ordinary bits including all chosen binary lifts, and $q$ indicate use of the four quarters. The average of $h+q$ over the complementary lifts on equal-parity mixed pairs and on other varying blocks is $K$. If $h\le2$, flipping on a largest residual $m$ if necessary gives
$$
 D\le1-2m+2m^2+14\delta^2+4(1/4+\delta)^2<7/4.
$$
For $h\ge3$ flip on a differing bit at cost at most twice the least perturbation difference there, as in the original proof. The result is
$$
 D\le(h+q)/4+2q\delta+14\delta^2.
$$
Thus $h+q\ge7$ for every choice. In particular $K'\ge8$ throughout.

Again join exactly the pairs with $K'=8$ and let $M$ be the number of missing edges. Treating every interclass charge in the ambient block as two restores precisely $p$ units. The [fifteen-column sum](README.md#2-a-graph-of-tight-pairs) therefore yields
$$
 M+\Delta+p/2\le6,\qquad
 \Delta=\sum_{\rm columns}\frac{\sum_F d_F^2-1}8, \tag{1}
$$
where $d_F$ is the signed bit imbalance in class $F$ of the column, including the refined classes defined above.

## 2. Passing to fewer vertices

As before a category specifies the bit value and class in a column. For $s\le9$ put
$$
 L(s)=\binom{\max(1,s-4)}2 .
$$
On any subset of the nine labels write $E$ for the sum of $L(m)$ over all its category sizes $m$, and $M_*$ for the number of missing edges in the subset. Then $E\le\Delta$, because each column has at most one category of size above five and $|d_F|\ge2m-9$ for that category on the original labels.

**Deletion criterion.** Suppose a subset of size $n=7$ or $8$ has no remaining mismatches. If
$$
 M_*+E < L(n), \tag{2}
$$
the packing is impossible.

Indeed prune a vertex if some column has no present neighbor of that vertex outside its category. At current size $s$, if the category has size $m$, the deletion removes at least $s-m$ missing pairs and reduces $E$ by at least $m-5$. Their sum is at least $s-5=L(s)-L(s-1)$ for $s\ge6$. Thus strict inequality persists and the size cannot drop below six. Moreover we start with $M_*\le n-3$, and this persists since no category can be constant under (2). In the terminal graph the cut argument of [the original proof](README.md#3-cuts-in-the-induced-graph) gives $A_{\rm cut}\le20B_{\rm cut}$. In detail, for a cut with both sides meeting at least two of the three groups, at least $s-2$ crossing pairs join different groups. At least one of these is present. If a side lies in one group, either there is no adverse edge or every vertex there has a present neighbor across the cut in a different group.

Use this ratio twenty in place of seven in [the final perturbation argument](README.md#4-paying-for-perturbations-and-heights). We have $20\delta\le5/28-\delta/2$, and the height calculation still uses seven as an upper bound on eight-edge degree. All remaining mixed pairs admit the two lifts with integral doubled coordinates in either frame. The proof uses only pair differences, so the class-specific origins used for recording bits cause no problem. This proves the criterion. It applies also when a column is treated as an ordinary axis and has just one class.

## 3. A connected graph test for the ambient block

Here is a second sufficient criterion on a retained set of eight or nine vertices.

1. All retained outsiders have the same $\sigma$. Write $U$ for the layers using $A$ having this same $\sigma$.
2. On the retained set $M_*+E\le3$ for nine vertices, and $M_*+E\le1$ for eight.
3. For each of the four $A$ coordinates the following graph is connected. Use the present edges between $A$ layers differing in that bit, together with all present edges between $U$ and the outsiders.

Under these conditions all columns outside the ambient block, including the appended parity, satisfy the same cut bound with ratio twenty without pruning. A vertex isolated from other categories would require $M_*\ge n-m$ in its offending column and $E\ge L(m)$, whereas $n-m+L(m)\ge n-5$. In both cases the remaining cut argument is as in Section 2.

To see why connectivity suffices, let $u_e$ denote a pair's vector of perturbation differences on the ambient block in frame $A$. Sum over retained present edges. Define
$$
 Z=\sum_{h=1}^4\sum_{e\in G_h}|u_{e,h}|
$$
where $G_h$ is the graph of condition 3. For each pair and each coordinate, summation along a path in $G_h$ bounds its absolute difference by the corresponding graph sum. Consequently
$$
 \sum_e\|u_e\|_1\le36Z.
$$

There are no quarter residuals on these vertices. For each pair subtract its nominal charge $K/4$ from the rounded upper bound for $D$, including the combined parity flip. Outside the ambient block the total error summed over present edges is nonpositive by the cut argument. Within the ambient block each perturbation difference has $\ell^1$ norm at most $2\|u_e\|_1$ in every frame, by Cauchy-Schwarz. The positive error per edge is at most $2\delta\|u_e\|_1$. For a differing bit within $A$, we can also subtract $(5/7)|u_{e,h}|$ since $h_{\rm total}\ge7$ bits differ for every lift. For an edge joining $U$ to an outsider, averaging over lifts and frames permits subtracting at least $(5/28)\|u_e\|_1$ by keeping just the gain measured in $A$. Drop all other gains, including those on mismatches involving $A$. Thus the ambient error totals at most
$$
 (72\delta-5/28) Z\le0 .
$$
This gives the same height contradiction as before, and proves the second criterion.

## 4. At most two outsiders

If $b\le1$ simply use the ambient coordinates throughout this block. In comparisons with an outlier keep its block translation zero. All rounding and any flip there can be performed at the other endpoint. This gives exactly the original proof.

If $p=0$, all charges already have the required lifts. When $b>0$, all doubled nominal differences in the block have even sum in $A$, since each outsider has equal $\sigma$ with every other label. After subtracting a common reference they are therefore integral in every used frame. The original theorem applies.

Suppose $b=2$ and $p>0$. This case uses a **new choice of nominal words**. In the block use ambient words on all nine vertices and allow either outsider word to be complemented. On comparisons of an outsider to an $A$ layer, either choice is attainable by translating the outsider as prescribed by the chosen lift.

Choose these complements so that the Hamming distance between the outsiders is at least their old charge. This is automatic for old charge at most two after choosing the larger distance. For an old charge of four, the two outsider frames agree and their doubled nominal difference in that frame has four odd entries. Applying a half-sign matrix gives four integers all of the same parity. Indeed any two rows differ in exactly two sign positions. Thus in $A$ their words are equal or complementary, and distance four is available.

The simultaneous toggle of both outsiders still preserves this choice. Some outsider and some $A$ vertex have differing $\sigma$, since $p>0$ and there are seven $A$ vertices. Toggle to make their distance in the ambient block three. Recompute $K,K'$ with this ordinary four-bit coding, retaining the same appended parity. The two-outsider distance has only increased weakly, and for all other comparisons the new words describe actual available lifts. Thus the new $K'\ge8$ on all pairs. The selected distance-three comparison now has $K'\ge10$ since its old block charge was one. The new labeling gives $M+\Delta\le6$ by the ordinary column count. Delete that outsider, losing at least one missing pair. Then $M_*+E\le5<L(8)$, and all remaining comparisons can use frame $A$ with the selected lifts. The deletion criterion applies.

## 5. At least three outsiders with the same parity

First take $b\ge3$ with all outsiders of one parity. Let $r$ be the number of $A$ layers of opposite parity, so $p=br\le12$. If $r=1$, deleting that layer leaves $M_*+E\le6-b/2<6$, sufficient by (2). For $r=2,\ b\ge4$ delete both, giving $M_*+E\le6-b<3=L(7)$.

For $r=2,\ b=3$ try deleting both as well. If the criterion fails, necessarily
$$
 M_*+E=M+\Delta=3.
$$
Thus neither of the deleted labels has a missing incident pair and no loss in $\Delta$ has been dropped. There are just four $A$ vertices in the retained set, and only three outsiders. Hence every ambient-block category there contributes zero to $E$. Each ambient column therefore had zero loss in $\Delta$. In particular the original six $A$ labels split three versus three in every coordinate, since the total imbalance sum of squares is one and their imbalance is even.

Restore both deleted labels. In each bit the graph on the $A$ vertices starts as $K_{3,3}$ before missing edges. Removing at most three edges can disconnect it only by isolating one vertex and using all three deletions. Indeed any cut with both sides of size at least two has at least four crossing edges. Such an isolated vertex must belong to $U$, since both opposite-parity labels have no missing incident pair. It reconnects via an outsider to another vertex of $U$. If there is no isolation, each outsider has a neighbor among the four vertices of $U$ since at most three pairs are missing. Thus Section 3 applies on all nine.

For $r\ge3$ the only possibilities are $(b,r)=(3,3),(3,4),(4,3)$. We have $M+\Delta\le3/2$. In each bit the five or six $A$ labels split with at least two on each side. Indeed on six a side of size at most one would contribute at least two to $\Delta$ from its squared imbalance alone after accounting for the odd outsider count. On five we have $br=12$ and $\Delta=0$. Hence their complete bipartite graph remains connected after at most one missing edge. Each outsider joins it through one of at least two vertices of $U$. This gives the connected graph test again.

## 6. Outsiders of both parities

Let $r\le4$ count the smaller $\sigma$ class among all nine, and $u,v$ the outsider counts in that class and its complement. Now
$$
 p=r(9-r)-(r-u)(9-r-v).
$$
It is at least eight, by taking $u=v=1$ as a lower bound. If $r\le2$, delete the smaller class. There are no mismatches left and $M_*+E\le2<L(9-r)$.

When $r=3,4$, using $u,v\ge1$, $u+v\ge3$ and $p\le12$ gives only the following choices.

| $r$ | $u$ | $v$ | $p$ |
|---:|---:|---:|---:|
| 3 | 1 | 2 | 10 |
| 3 | 1 | 3 | 12 |
| 4 | 1 | 2 | 11 |
| 4 | 2 | 1 | 12 |

Delete the unique outsider of one parity. On the remaining eight, $M_*+E\le M+\Delta\le1$. The original five or six $A$ vertices all remain and split at least two versus two in each coordinate by exactly the imbalance argument of Section 5. Again at most one edge is missing and $|U|\ge2$ in all rows. Section 3 applies.

This exhausts the possibilities. The counting and attaining construction are those of [the original proof](README.md#4-paying-for-perturbations-and-heights). $\square$

