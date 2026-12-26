# Fifteen dimensions with independent Hadamard blocks near the half-grid

**Theorem.** Take complete disjoint layers
$$
 \{h_i\}\times(x_i+U_iD_{14})\subset\mathbb R\times\mathbb R^{14}
$$
at separation $\sqrt2$. Allow arbitrary heights with repetitions. Make the following local assumptions for any nine occurrences of span strictly less than $1/2$.

1. Their internal frames respect a common orthogonal decomposition into four-spaces and individual axes. On each four-space the relative matrices are half-integral.
2. There is a common origin $o$ and a choice of representatives
$$
 x_i=o+a_i+z_i,\qquad
 2U_j^\top a_i\in\mathbb Z^{14},\qquad
 \|U_j^\top z_i\|_\infty\le1/84
 \quad\text{for all }i,j.
$$

Then no nine occurrences have such a span. The sharp upper number density is **eight**. The frame partitions can vary independently across the four-spaces. In particular for a varying block any nominal shifts given by half the vectors of $D_4$ in one of its frames are allowed. The perturbations can be arbitrary vectors of Euclidean norm at most $1/84$.

This extends the [parallel perturbation argument](../../perturbations.md) to some varying frames. In the parallel case the larger tolerance $5/112$ is already available there. The method here uses the [two complementary lifts](../multi/README.md#simultaneous-lifts) of the fourteen-dimensional argument. All steps below are by hand.

## 1. Distances and the effect of complementary lifts

Assume a forbidden set of nine. Use a single choice of coordinates for each frame up to signed permutation. In a varying four-space distinct frames have relative matrix $H/2$ with $H$ a sign matrix. In particular for any nominal shift $a_i$, its doubled coordinates in one frame have even sum, since applying $H/2$ to them gives integers in another frame. On a constant block split off the four individual axes.

In each coordinate of a frame record the bit of $2a_i$ there, reduced modulo two. For a varying block each label uses its own frame for recording bits. On each pair define the integer $K$ by summing

* the Hamming distance in all individual axes,
* the four-bit Hamming distance in each varying four-space with agreeing frames on the pair,
* two in each four-space where the frames differ on the pair.

By the even-sum property, $K$ modulo two depends only on the two word parities on the individual axes. Append that parity as the fifteenth bit of each label, and let $K'$ be $K$ plus the disagreement of the appended bits. Then $K'$ is even.

Fix a pair and write $g$ for its height gap, $D$ for its squared internal distance. On every mixed block, meaning a four-space with differing frames on this pair, choose one of the two frames for rounding. In it the nominal difference doubled has integral coordinates. An integer translation of the opposite site realizes either that same pattern of bits or its complement, as all columns of $H$ are odd. Use the independent lift construction of [the simultaneous proof](../multi/README.md#simultaneous-lifts). There are at least two actual common axes, so after rounding we can fix combined parity by one flip in any chosen coordinate and then adjust both site parities together on a common axis.

Let $h$ count differing bits across all fourteen internal coordinates for this choice of lifts. Put $\delta=1/42$. In any coordinate the absolute perturbation difference $u$ in the selected frame satisfies $u\le\delta$. Before any parity flip the residual has magnitude $u$ on agreement, $1/2-u$ on disagreement. In particular
$$
 D\ge2-g^2>7/4 .
$$
If $h\le2$, flipping on a largest residual $m$ if necessary gives
$$
 D\le 1-2m+2m^2+14\delta^2<7/4.
$$
For $h\ge3$ one can flip on a differing bit at cost at most twice the least $u$ there. Thus
$$
 D\le h/4+\delta\sum_{\rm agree}u
       -(1-2/h-\delta)\sum_{\rm differ}u.
$$
This excludes $h\le6$ as well. Hence $h\ge7$ **for every choice of lifts**.

Average independently over both lifts and both frames in each mixed block. There the average contribution to $h$ is two, so $K\ge7$ and $K'\ge8$. Put $P$ and $Q$ equal to the sums of $u$ on agreeing and differing bits, respectively, in the nonmixed coordinates of this pair. Let $R$ be the sum over its mixed blocks of the two $\ell^1$ norms of the perturbation difference, one in each frame of the pair. The preceding estimate gives
$$
 D\le K/4 +\delta P-(5/7-\delta)Q-(5/28-\delta/2)R. \tag{1}
$$
Indeed in either frame of a mixed block, each bit agrees in one lift and differs in the other. The factor $1/2$ from averaging frames is included in the last coefficient. We also have $D\le K/4+14\delta^2$.

## 2. A graph of tight pairs

Call an edge present if $K'=8$ and write $M$ for the number of missing edges. To count the sum of $K'$ over all 36 pairs use fifteen columns. Each ordinary column, including the appended parity, has just one frame class. In each four-space match the four coordinate positions between classes in any order. For each such position charge one for differing bits within a class and $1/2$ on any pair in different classes. This gives exactly the desired sum because the four mixed charges add to two per block.

In any column let $n_{F,0},n_{F,1}$ count the two bit values within each frame class $F$, and put $d_F=n_{F,0}-n_{F,1}$. Its total charge is
$$
 \sum_F n_{F,0}n_{F,1}+\frac12\sum_{F<G}|F||G|
  =\frac{81-\sum_F d_F^2}4 .
$$
It is at most twenty since nine is odd. Subtracting $8\cdot36$ from $15\cdot20$ gives the budget
$$
 M+\sum_{\rm columns}\frac{\sum_F d_F^2-1}8\le6. \tag{2}
$$
Here each missing edge uses at least two units in the original excess.

Call a class with a specified bit in a specified column a category. If its size is $m\ge5$, then $|d_F|\ge 2m-9$ and that column costs at least $\binom{m-4}2$ in (2). In particular $m\le8$.

Repeatedly remove a vertex if in some column it has no present neighbor in another category. This leaves an induced graph $G$ on $n\ge7$ vertices with at most two missing edges if $n=8$ and none if $n=7$. To see this let $m$ be the original largest category size. A removal on $s$ remaining vertices discards at least $s-m$ missing pairs.

* For $m\le5$ the first removal uses at least four missing pairs and the next would need three more.
* For $m=6$ at most five are missing initially. Two removals would use at least three and two, leaving none.
* For $m=7$ at most three are missing. There can be only one size-seven category by (2). A removal in a category of size six or less would require at least three missing pairs, exhausting the budget alongside a size-seven category and precluding even a size-six category. So a first removal must be for the size-seven category. After this removal only one missing pair can remain and all categories have size at most six.
* For $m=8$ there are no missing edges.

## 3. Cuts in the induced graph

Fix a column and one frame class $F$ for that column. Divide vertices into categories $F_0,F_1$ and a third group of all vertices outside $F$. For any cut of the vertices let $A$ count present edges crossing the cut within $F_0$ or within $F_1$, and $B$ count present edges crossing it between different groups. We claim
$$
 A\le7B. \tag{3}
$$

If one side lies in a single group, the claim is immediate for the outside group. Otherwise each vertex of that side has a neighbor outside its category by construction of $G$. Thus the side contributes at least one $B$ edge per vertex and at most $n-2\le7$ potential $A$ edges per vertex.

Suppose both sides meet at least two groups. For side sizes $s,t$ the number of crossing pairs within groups is at most $(s-1)(t-1)+1$. Indeed the dot product of their three group counts is maximized by concentrating each vector on two entries, with the largest entries aligned. Hence at least $s+t-2=n-2$ crossing pairs join different groups. When $n\le8$ at most two pairs are missing, so $B\ge3$ while $A\le16$. When $n=9$ we have $A\le13$ and $B\ge1$, so only $B=1$ needs attention.

This forces all six missing pairs to be crossing between groups, with exactly seven such pairs before deletions. By (2) all categories have size at most five. If the smaller side has size two then $A\le2\cdot7-7=7$. Otherwise $s,t\ge3$ and equality in the dot product bound forces some group to have $(s-1)+(t-1)=7$ vertices. Indeed each vector is a convex combination of permutations of $(s-1,1,0)$ or $(t-1,1,0)$ respectively, and all contributing pairs must align their unique largest entries. This group must be the outside group, leaving at most one pair contributing to $A$. This proves (3).

## 4. Paying for perturbations and heights

For each internal coordinate in each frame class $F$, threshold the perturbations of **all** retained labels projected onto that axis. Integrate (3) over the threshold, so each edge is weighted by the absolute difference in that coordinate. A mixed pair is counted once from each endpoint frame in the $B$ sums, never in the $A$ sums. Summing yields
$$
 \sum_G P\le7\sum_G(Q+R).
$$
Since $7\delta\le5/7-\delta$ and $7\delta=5/28-\delta/2$, equation (1) gives $\sum_G D\le\sum_G K/4$. Each present edge has $K=7$ or $8$. The packing inequality gives
$$
 \sum_{K=8} g^2\ \ge\ \sum_{K=7}(1/4-g^2), \tag{4}
$$
where sums are over $G$.

By the appended parity column every retained vertex has a neighbor with $K=7$. Each such edge satisfies $g^2\ge1/4-14\delta^2$, hence $g>3/8$. Place heights in $[0,1/2)$ and split at $1/4$. Every seven-edge changes sides. Every eight-edge stays on one side, since applying (3) to the cut recording whether the parity bit equals the side bit gives $B=0$ and hence $A=0$.

Let $b_i$ be the distance to the endpoint $0$ or $1/2$ of the vertex's side. On seven-edges put $a=1/2-g=b_i+b_j$, so $0<a<1/8$ and $1/4-g^2=a(1-a)>7a^2$. On eight-edges $g^2\le b_i^2+b_j^2$. Each vertex has at most seven eight-edge neighbors and at least one seven-edge neighbor. Therefore
$$
 \sum_{K=8}g^2
 \le 7\sum_i b_i^2
 \le 7\sum_{K=7}(b_i+b_j)^2
 <\sum_{K=7}(1/4-g^2).
$$
This contradicts (4).

Every half-open height interval of length $1/2$ thus has at most eight occurrences. Each layer has covolume two and uniformly bounded fundamental tile diameter. Counting as in [the fourteen-dimensional theorem](../blocks.md#4-density) gives upper number density eight. The [common-frame half-grid construction](../../../../geometry/unions.md#layer-extension-with-a-common-grid-in-dimensions-1416) achieves it. $\square$

