# Five omissions still force a common lattice for the selected subset

**Theorem.** Use separation $\sqrt2$ in dimension five. Suppose each site in a nonempty subset $A$ of the packing has 35 or more other sites of $A$ at positions prescribed by some local copy of the $D_5$ root system. Then the sites of $A$ all belong to a single isometric copy of $D_5$, in which their prescribed root systems agree. This strengthens the zero-error alignment assertion of [the four-omission theorem](../a11/extension.md). The other sites of the packing need not belong to this lattice. This argument alone does not give the sharp density bound with five omissions.

Choose one such frame at each site of $A$ and select every other site of $A$ lying at a prescribed position. Write $R=\{\pm e_i\pm e_j:i<j\}$, using any frame as coordinates. Join roots of pairing one in the root graph. The graph has degree 12.

## Extra contacts

At a site of $A$ call a contact of the packing extra if its displacement $y$ is outside the chosen root system. There are at most three extra contacts. If there are three, all five omissions are needed and they do not have a common graph neighbor.

Here are the finite checks behind this statement, in [align5.py](align5.py). Each extra has a violation set $D=\{r:\langle y,r\rangle>1\}$ contained in the omissions by separation. Consider the polytope with pairings at least one on $D$ and at most one on the remaining roots. Enumerate subsets through size five. For nonempty sets it suffices to include a fixed root by transitivity and reduce under its 96 signed permutation symmetries. All nonempty polyhedra are bounded, as checked by exact generator conversion. Discard sets on which a required strict inequality never holds. When every vertex has squared norm at most two, only a vertex of squared norm two outside $R$ with exactly the required violations could qualify. When these tests discard the case, skip it. The retained sets have the following necessary shapes.

* A triple has closed graph neighborhood of size 21.
* A four-set contains at least five edges.
* A five-set contains at least eight edges.

On the remaining polytopes use the vertex cut of [the earlier proof](../a11/extension.md), §1. For vertices $v_i$ and convex coefficients $a_i$, a possible contact $y=\sum a_i v_i$ requires $\sum a_i(\|v_i\|^2-2)\ge0$. The image of this cut simplex is the convex hull of a list $W_D$ given by retained vertices and interpolations on all crossing pairs. Each extra uses at least one nonroot point in that combination by strict convexity. Disallow a pair $D,E$ if all pairings between $W_D,W_E$ are at least one and all between their nonroot members strictly exceed one. The two extras would then violate separation.

For each possible five-set of omissions, allowing enlargement to five if needed, test the eligible subsets again in their actual relative coordinates. Repeated violation sets are always disallowed. Of the triples of pairwise allowed distinct sets, the only surviving ones have union the entire five-set, without a common graph neighbor, and admit no fourth distinct set. This proves both assertions.

## Frames across a selected step

Let $p=0$, $q=r\in R$ a selected step from $p$. Let $S$ be the system of $q$ and $H=R\cap S$. The intersection is closed under reflections by its members.

* If $r\notin H$, then at $q$ the reverse step is extra. Of the 12 neighbors $s$ of $r$ in $R$, at least seven are selected at $p$. Of the corresponding labels $s-r$ at $q$, at least five belong to $H$ since there are at most two more extras. Their negatives are five neighbors of $r$ belonging to $H$.
* If $r\in H$, there are at least six neighbors of $r$ in $H$. Indeed common neighbors occur in pairs $s,r-s$. Fewer than six would leave at least eight noncommon directions on each side, comparing around $r$ at $p$ and $-r$ at $q$. Each side selects at least three, giving three extras at the other end. This forces exactly eight noncommon directions and all five omissions among these eight in each frame, contrary to the common-neighbor restriction on omissions.

The checker closes every possible five- or six-set from these tests by reflections, adding $r$ before closure in the second test, and skipping closures containing $r$ in the first. Up to the choice of $r$ these are all cases. Besides agreement, three possibilities remain.

**A coordinate $D_3$ and a disjoint root.** This forces agreement. Indeed take the disjoint root to $e_4+e_5$ in either system. The orthogonal roots there consist of the coordinate $D_3$ and the isolated pair $\pm(e_4-e_5)$, so the common $D_3$ must be that entire coordinate subsystem by connectivity. Its coordinate axes are determined by sums of orthogonal roots. In the complementary plane, one root direction identifies the other orthogonal root line and hence both coordinate axes. Thus the two systems have the same coordinate axes.

**A clique of four.** In each system these four roots share a signed coordinate, with distinct other coordinates. Indeed their two-element supports intersect pairwise and are distinct, and without a common coordinate there can be at most three such supports. Thus they can be matched term by term by a signed permutation in standard coordinates. Their span has codimension one, so disagreement requires reflection across that span. After changing signs one can take the normal to be $(1,1,1,1,1)$. In these coordinates
$$
 S=\{v-\tfrac25(\textstyle\sum v_i)(1,1,1,1,1):v\in R\}.
$$
By permutations and global negation the step $r$ is $e_1+e_2$ or $e_1-e_2$. Both cases are impossible by a short conflict test. Rows $s\in R$ and columns $t\in S$ conflict when $0<\|s-r-t\|^2<2$. Each conflict requires an omission at one endpoint. A column with $0<\|r+t\|^2<2$ is automatically omitted by separation from $p$. The checker uses coordinates multiplied by five. Starting with the required column omissions, take any row with an unremoved conflict. Either omit the row or remove all its conflicting columns and proceed. In both tests every branch exceeds the budget of five on some side.

**A coordinate $D_4$.** The common hyperplane must be coordinate in both frames. For a normal having $z$ zero coordinates and positive absolute values of multiplicities $m_j$, the number of orthogonal roots is $4\binom z2+2\sum_j\binom{m_j}2$, at least 24 only for $z=4$. If the systems disagree their exterior root sets are disjoint. In first-frame coordinates the exterior roots of $S$ are $u\pm e_5$ with $u$ a unit vector pairing integrally with $D_4$. Such a vector is a signed coordinate vector or has four entries $\pm1/2$. In the first case all other horizontal unit vectors in this orthonormal basis are signed coordinate vectors by orthogonality, giving agreement.

In a disagreement at most one exterior contact from the other system can occur at either end. Indeed $u\pm e_5$ forces omission of all four $\operatorname{sign}(u_i)e_i\pm e_5$ with the indicated normal sign. Two such cliques have union of size at least six since different horizontal vectors are orthogonal or opposite and thus differ in at least two signs. This exceeds the budget. The step $r$ is therefore common. Otherwise at $q$ the reverse step and at least one more contact would be exterior, as only six of the twelve comparison neighbors could belong to the common $D_4$ and at least seven are selected.

It follows that each disagreement is along a common step, with at least three of the four adjacent exterior directions omitted at either end. The checker verifies that a fixed omission set allows **at most three** possible disagreement steps over all coordinate choices of the normal combined. For this it tries each of the five coordinates, and each step not using that coordinate, counting adjacent omitted labels using the coordinate. The test only increases its candidate set on enlarging the omissions to five.

Now take any disagreement. Of the eight common $D_4$ directions adjacent to $r$, at least six are selected at $p$ since three omissions are already exterior. Each is a site of $A$ also selected by $q$ in its own frame. Of these six at most two can disagree with $p$ and at most two with $q$, since the original step already counts at both endpoints. Some intermediate site agrees with both, a contradiction.

## One component

Each component of selected steps now lies in a single lattice. Inside its lattice, every position lies in or adjacent to the component. To prove this take a component site nearest the position, writing its displacement in sorted nonnegative absolute coordinates $a_1\ge\cdots\ge a_5$. If its squared norm is at least four, there are at least six roots whose pairing with the displacement exceeds one, and subtracting these roots comes closer. When $a_1=1$ there are at least four ones giving six pairs. When $a_1\ge2$ all four sums $a_1+a_j$ exceed one. Either at least two differences also do, or at least three of the other coordinates are positive, giving three further sums. In both cases the five omissions cannot suppress all closer steps.

At any lattice vacancy relative to this component consider its occupied shell labels. They induce minimum graph degree eight because each occupied neighbor already lacks the vacancy. An adjacent pair has just five common graph neighbors, so at least $8+8-5=11$ shell labels are occupied. Each occupied site accounts for at most five vacancies. Counting incidences in balls with the fixed-width boundary error shows that each component has lower number density at least $(11/16)/2$. Two components would give lower number density at least $11/16$, exceeding the [integration bound](cross.md) $7/(2\operatorname{vol}(B_1))=105/(16\pi^2)$. This proves the theorem.

The common lattice containing $A$ is unique. Any other such lattice would also give an admissible star at every site of $A$ since all pairs at distance $\sqrt2$ have root differences in either lattice. Use its star at one site and the original choices at all other sites. Agreement just proved identifies the root systems, and a common site fixes the translation modulo that lattice.

Run `venv/bin/python sprint/a48/align5.py` from the repository root with assertions and pplpy. See the [recorded output](align5.log).

## What happens to nearest assignments

The [earlier nearest-assignment argument](../a11/extension.md) at four omissions cannot extend unchanged. At **five omissions** the entire packing need not admit an injective assignment to nearest positions of this lattice, even with a common frame on $A$ and even under periodicity. The bound of four omissions is therefore optimal for that specific assignment property.

Delete the following 19 sites of $D_5$ and insert the pair $\pm3e_1/4$.
$$
 \{0,\pm2e_1\}\ \cup\ \{\pm e_1\pm e_j:2\le j\le 5\}.
$$
The inserted pair has separation $3/2$. Any undeleted lattice position of norm at least two has either absolute first coordinate at most one, giving squared distance at least $4+9/16-3/2>2$ from the pair, or squared norm at least six. In the latter case the triangle inequality suffices. The undeleted roots are perpendicular to $e_1$, so also give separation. Both inserted sites have **the same unique nearest lattice position**, the origin. Indeed the squared distances to roots are at least $2+9/16-3/2>9/16$, and all longer nonzero lattice vectors give distance at least $2-3/4$.

Let $A$ be the remaining lattice sites. In the sumsets of the displayed deletion and the 40 roots, the counts outside the deletion of multiplicities $1,2,3,5$ are $128,8,112,24$ respectively and no others occur. Run `venv/bin/python sprint/a48/nearest5.py` for the [short enumeration](nearest5.py) and [recorded output](nearest5.log). Hence every site of $A$ loses at most five prescribed neighbors. Repeating at periods $20\mathbb Z^5$ keeps changes disjoint and the same count. The construction has density strictly below $1/2$ and does not disprove the upper density or equality claim at five omissions. If saturation is desired, insert further sites until maximal on the compact period torus and lift. Disjoint balls force termination. Keeping $A$ unchanged preserves the obstruction.

## Qualitative stability of the common charts

For any fixed $L,\delta>0$ the theorem implies a uniform positive tolerance for the following local conclusion. If $A$ has 35 prescribed neighbors per site at that tolerance, every ball of radius $L$ centered at a member $p$ of $A$ admits a common chart to error $\delta$. All sites of $A$ in the ball lie within $\delta$ of positions of the lattice centered at $p$ in its given frame. All their prescribed root systems agree with that of $p$ up to an orthogonal map of operator difference at most $\delta$ from the identity. Also every point of space lies within three of $A$.

Indeed take a contrary sequence with errors tending to zero. For the chart assertion center the sequence at the violating member of $A$. For the distance assertion center at a point at distance three using nonemptiness and continuity. Pass to a pointed limit with labels and frames by local packing bounds and diagonal extraction. Selected lists persist and the limiting subset is nonempty. The common lattice theorem applies. Agreement in that lattice contradicts the chart violation since every bounded sequence of offending sites has a subsequence converging with frames. The distance violation contradicts the upper bound $\sqrt{5/4}+\sqrt2<3$ from the lattice covering radius and the occupied-neighbor property.
