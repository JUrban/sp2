# Arbitrary perturbations of an ambient half-grid with Hadamard blocks in 15D

**Theorem.** In $\mathbb R\times\mathbb R^{14}$ pack complete disjoint layers
$$
 \{h_i\}\times(x_i+U_iD_{14})
$$
at minimum separation $\sqrt2$, allowing repeated heights. For every nine occurrences of span strictly below $1/2$ make the following assumptions, local to the nine.

* In a common orthonormal basis the frames use individual axes and up to three independent coordinate four-spaces. On each four-space the layer frames are half-integral relative to that basis, up to permuting columns.
* Representatives of the shifts have the form $x_i=o+a_i+z_i$ for a common origin $o$, **arbitrary** nominal shifts $a_i\in\tfrac12\mathbb Z^{14}$ in the common basis, and errors satisfying
$$
 \|z_i\|_\infty\le1/1008,\qquad
 \|U_j^\top z_i\|_\infty\le1/1008\quad\text{for all }i,j .
$$

Then no nine occurrences have such a span. The sharp upper number density is **eight**. In particular the error conditions hold if all perturbations have Euclidean norm at most $1/1008$, or if all have sup norm at most $1/2016$ in the common basis. For the latter observation each row of a block has absolute sum at most two.

We extend the [one ambient block proof](ambient.md). Each four-space has an ambient frame $A$ and at most two other frames $B,C$. All distinct frames have relative matrix a Hadamard matrix divided by two. We will apply the [perturbation and height comparison](README.md#4-paying-for-perturbations-and-heights) on an induced subset of the nine labels, using connectivity in every block with surviving parity mismatches.

## 1. Counting mismatches

Assume a forbidden set of nine. Use the definitions of [the one-block charges](ambient.md#1-charges-and-mismatches) independently in each block. A label whose frame differs from $A$ in a block is called an outsider there. With at most one outsider use the ambient coordinates throughout that block. All adjustments can be made on an $A$ layer in each comparison.

In each other block use the parity $\sigma$ of the doubled nominal coordinates in $A$. The classes are all labels with frame $A$ together, and each other frame subdivided by $\sigma$. Within classes charge the Hamming distance in their recorded bits. Between classes charge two for equal parity and one for differing parity, the latter comparisons being the mismatches. Let $p_j$ count these in block $j$. For $p_j=0$ the nominal differences are compatible in every frame, as explained in [Section 4 of the one-block proof](ambient.md#4-at-most-two-outsiders). With at most one block having $p_j>0$, that proof or the [compatible-frame theorem](README.md) already suffices. In applying those proofs, nominal shifts on the compatible blocks can be recentered separately. A lone outsider treated in ambient coordinates is used only as above, with translations and parity flips in that block performed on an ambient endpoint.

Let $K$ sum the charges on a pair, including ordinary Hamming charges on individual axes. Append the bit given by the sum modulo two of the ordinary word parity and all block $\sigma$ bits. Then $K'$ including this last disagreement is even. We check $K'\ge8$ before restricting the labels.

Use $D$ for the squared internal distance and $g$ for the height gap, so $D\ge2-g^2>7/4$. For each pair choose lifts independently, with the [simultaneous parity correction](../multi/README.md#simultaneous-lifts) using one of at least two common axes. A mismatch between outsiders uses four quarters in place of binary residuals. Write $q$ for the number of such blocks on this pair and $h$ for the total number of differing bits on the other coordinates, after choosing lifts. Put $\delta=1/504$. If $h\le2$ and $m$ is the largest residual, we obtain
$$
 D\le1-2m+2m^2+14\delta^2+4q(1/4+\delta)^2<7/4.
$$
For $q=0$ use $0\le m\le1/2$. For $1\le q\le3$ use $1/4-\delta\le m\le1/2$. If $h\ge3$, flip on a differing bit if needed as in the one-block proof to get
$$
 D\le(h+q)/4+2q\delta+14\delta^2.
$$
Thus $h+q\ge7$ in every choice, so its average $K$ is at least seven.

Join a pair when $K'=8$ and let $M_0$ count missing pairs on the nine vertices. With $d_F$ the signed imbalance of a class in a column, the [same column count](ambient.md#1-charges-and-mismatches) gives
$$
 2M_0+2\Delta+\sum_j p_j\le12,\qquad
 2\Delta=\sum_{\rm columns}\frac{\sum_F d_F^2-1}4 . \tag{1}
$$
In fact the ceiling is $15\cdot20=300$ against a demand of $8\cdot36=288$. Treating all interclass comparisons as two restores $\sum p_j$ units, including repeated mismatches on the same pair.

Write $\Delta_j$ for the part of $\Delta$ in each block having $p_j>0$, and assign it an integer $e_j=\lfloor2\Delta_j\rfloor$. Use the fixed allowance
$$
 E=12-2M_0-\sum p_j\ge2\Delta .
$$
Each block's four-column contribution $2\Delta_j$ is in fact integral. To see this, each fixed class of odd size has $d_F^2\equiv1\bmod4$ in each of its four positions and an even size gives zero modulo four throughout. The four subtractions of one also sum to zero modulo four. Thus $e_j=2\Delta_j$ exactly.

## 2. First restriction of the labels

A block with mismatches between outsiders will be called a quarter block. Write $r\le4$ for the smaller parity class among the nine, and $u,v$ for the outsider counts in that class and its complement. Then
$$
 p=r(9-r)-(r-u)(9-r-v).
$$
A quarter block has $u,v\ge1$ and hence $p\ge8$, so there is at most one. For each such case the checker deletes one outsider constituting its whole parity among outsiders, trying both choices if either is possible. It verifies success for at least one choice. After this deletion no quarter comparisons remain.

In each block with positive $p$ and no quarters originally, the $b\ge2$ outsiders all have the same parity. If $r$ ambient labels have the other parity, then $p=rb$. These two descriptions exhaust the initial cases.

## 3. Sufficient conditions on the remaining graph

Consider any retained set of $n$ labels with no quarter comparisons. Call a block live when a mismatch remains. In a live block write $U$ for the ambient labels matching the outsiders' parity and $R$ for the other ambient labels. Every other block has the ordinary compatible-frame charges, possibly with an empty frame class. Count its columns, the individual axes, and the appended bit as ordinary columns. Define a category by specifying the bit value and frame class in one column, as in [the nine-label argument](README.md#2-a-graph-of-tight-pairs).

The following conditions suffice for a contradiction.

1. The number of remaining missing pairs is at most $n-3$.
2. In each ordinary column each vertex has a present neighbor of another category.
3. In each live block and each of the four ambient coordinates the following graph is connected. Use present edges between ambient labels differing in that bit and present edges joining $U$ to outsiders.

Indeed conditions 1 and 2 give the cut comparison with ratio twenty in [the deletion criterion](ambient.md#2-passing-to-fewer-vertices). For each ordinary internal column fix one frame class and threshold the projections of all perturbations on its axis. Integration bounds the sum of adverse terms by twenty times the favorable terms, counting mixed edges in each endpoint frame. Thus the sum of errors over present edges from all ordinary columns is nonpositive as $20\delta\le5/28-\delta/2$.

For each live block apply [the connected graph estimate](ambient.md#3-a-connected-graph-test-for-the-ambient-block). Namely let $Z$ sum the absolute perturbation differences on the four indicated graphs, in their respective ambient coordinates. Connectivity bounds the sum over all present edges of the ambient $\ell^1$ differences by $36Z$. The block's total error is at most $(72\delta-5/28)Z\le0$. These estimates add across blocks because the parity-flip allowance has already been apportioned among all differing coordinates. Indeed there are no quarters and for every simultaneous lift $h\ge7$, giving the same coefficient $1-2/7=5/7$ before averaging over the two lifts and frames.

Consequently $\sum D\le\sum K/4$ on the retained present edges. Each has $K=7$ or $8$ and $D\le K/4+14\delta^2$, so each seven-edge has $g>3/8$. The appended parity column is ordinary. Hence every vertex has a seven-edge and the cut bound on that parity column puts every eight-edge on one side of the height split. The [same degree argument](README.md#4-paying-for-perturbations-and-heights) contradicts the summed inequality. This proves sufficiency.

## 4. Finding a retained set

The [finite check](check.py) uses a recursion whose states store $n$, an upper bound $M$ on remaining missing pairs, the unchanged $E$ and one tuple
$$
 (a,u,r,b,e)
$$
per live block. Here $a$ counts **original** ambient labels, $u=|U|$, $r=|R|$, $b$ counts retained outsiders, and $e=e_j$. After deleting any vertex discard a tuple if $r=0$ or $b=0$. Such blocks contribute ordinary columns from that point on.

A state is certified only for $n\ge6$ and $M\le n-3$. If conditions 2 and 3 hold we are done. Otherwise it suffices to handle every possible witness to a failure, by deleting a vertex and invoking the recursion. There are two tests.

**An ordinary column fails.** A surviving category of size $m\ge5$ entails original imbalance at least $2m-9$ and hence
$$
 (m-4)(m-5)\le E-\sum_{\rm live}e .
$$
Use the largest permitted $m$ up to $n$, allowing all $m\le5$. A vertex missing all neighbors outside its category has at least $n-m$ missing incident pairs. When possible, delete it with $M$ reduced by $n-m$. The current types $U,R,$ outsider of this vertex are unknown, so require recursive success for every choice in all live blocks. A possible constant category is conservatively treated as a failed check.

**A live graph is disconnected.** For a coordinate let $x,y$ be the counts of one bit value in $U,R$, choosing the bit with $2(x+y)\le u+r$. Its opposite occurs $u+r-x-y$ times. Thus the original absolute imbalance in $A$ was at least
$$
 d=\max(a\bmod2,\ 2(u+r-x-y)-a).
$$
Necessarily $d^2-(a\bmod2)\le4e$. This uses the contribution of the single column to $2\Delta_j$ and the fact that if $a$ is even some outside class has odd size. Enumerate all permitted splits.

There are five groups $U_0,U_1,R_0,R_1,$ outsiders, in order numbered from zero. The prospective edges connect groups
$$
 01,\quad 03,\quad12,\quad23,\quad04,\quad14.
$$
Try all counts per group on one side of a cut of size one through $\lfloor n/2\rfloor$. If the graph disconnects across that cut, every crossing prospective edge must be missing, so discard this witness if their count exceeds $M$. Otherwise record the maximum forced missing degree for each of the three types $U,R,$ outsider over vertices of that type, marking an absent type by $-1$. These degrees depend just on the counts on the two sides. For each such triple it suffices to find one type for which deletion of a vertex attaining that degree succeeds. Decrease $M$ by the degree and try all possible types of that same vertex in the other blocks.

The recursion strictly decreases $n$. In either test a successful branch makes a valid choice for the actual vertex data, since all unknown types are tried universally. Only a disconnection witness or the initial quarter block requires a choice among available vertices, which can depend on the configuration.

## Replay

From the repository root with Python and assertions enabled, run

    venv/bin/python sprint/a17/rotation/fifteen/check.py

The checker enumerates all initial multisets of two or three positive-$p$ blocks allowed by (1), every $M_0$ and all nonnegative allocations of the $e_j$ with sum at most $E$. In the quarter case the initial deletion may affect every other block and the checker requires success for all such effects.

| Positive-$p$ blocks | No quarters | One quarter block |
|---:|---:|---:|
| 2 | 769 | 138 |
| 3 | 603 | 11 |

All 1,521 initial tests pass. The computation uses only integers and the Python standard library. The [case with one positive-$p$ block](ambient.md) and [the no-mismatch case](README.md) are by hand. This excludes the forbidden window. The covolume-two count and [common-frame construction](../../../../geometry/unions.md#layer-extension-with-a-common-grid-in-dimensions-1416) give the sharp density. $\square$

