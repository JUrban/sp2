# Several four-dimensional frame blocks in dimension fourteen

**Theorem.** Take disjoint full layers
$$
 \{h_i\}\times(b_i+U_iD_{13})
$$
at center separation $\sqrt2$, with arbitrary shifts and heights, including repeated heights. Use a fixed orthogonal decomposition into at most three four-spaces and individual axes. Each frame $U_i$ respects this decomposition after permuting its columns. Within each four-space the relative matrices are half-integral. Then every interval of length strictly less than $1/2$ contains at most four layer occurrences. The sharp upper number density is **four**, or center density **$1/32$**.

As [for one block](../README.md), it suffices to make the frame assumption just in each five-layer window of span below $1/2$, possibly with different decompositions. The theorem permits different frame partitions of the layers on every block. The restriction to a common decomposition within a window matters here.

## Simultaneous lifts

Assume a forbidden window, label its five layers and double coordinates, stretching the doubled heights slightly as [in the parallel proof](../../line14.md). For each pair let $D$ be its squared internal distance and $v$ its stretched height difference. Then $4D+v^2\ge8$, strictly for unequal heights, and $4D>7$.

Frames are identified up to signed permutations within a block. Distinct frames have relative matrix $H/2$ with $H$ a sign matrix, by the observation in [the one-block theorem](../README.md). Classify each block as follows.

* With at least four equal frames use four ordinary columns in the repeated frame. For a comparison involving an outlier keep the outlier's block translation zero and make all adjustments in the repeated frame. This works even for an arbitrary outlier frame.
* With exactly three equal frames call it a triple block. In local labels $0,1,2$ share a frame $A$ and form its triangle, and $3,4$ form its outside pair.
* With all classes of size at most two use the [four balanced binary columns](../mixed.md#application-to-a-split-into-two-pairs-and-one-singleton), giving charges four on equal-frame pairs and two on different-frame pairs. Call this a word block.

Within each block for any pair, select the axes of either endpoint as the rounding frame, respecting the outlier convention above. With distinct frames each of the two complementary lifts in those axes is available, by an integer translation on the other endpoint. With these choices fixed, round the remaining difference in the selected axes. No parity constraints have yet been imposed. This construction is independent in every block, with possibly different rounding endpoints. A flip to the next integer on any selected coordinate toggles the combined parity of the two sites. Once the combined parity is even, if necessary add the same unit translation to both sites along an actual common internal axis. There is always one since $3\cdot4<13$. Both sites now have even parity without any change of residuals. Consequently each system of choices permits the usual single parity flip on the largest residual.

## Scalar bounds with several blocks

Use the preliminary functions $w,\psi$ of [the cost argument](../block.md), with $w$ on ordinary columns and its preliminary charges in each triple block, including its **minimum** over both endpoints and lifts for distinct frames. Each word block receives the binary charges above. With no word blocks these preliminary charges bound $4D+v^2$ by the simultaneous construction and [parallel scalar argument](../../line14.md#1-five-layers-and-one-extra-coordinate). More generally apply the following rules to any prescribed choices of lifts on all nonword blocks.

* If a word block has equal frames on this pair, it pays for parity by itself. With maximum residual $r$, its cost including a flip is at most $4r^2+4(1-r)\le4$. Other word blocks need only squared costs, bounded by their charges by choosing a nearer lift.
* With two or more word blocks all having different frames on this pair, choose on each a lift whose residuals sum to at most two, available by complementation. Let $r$ be the maximum on the first two blocks together. Their squares sum to at most $4r$, so the flip fits in their combined charge of four. This is the two-block saving of [the supplementary-block argument](../../../a53/four/supplement.md).
* With just one word block having different frames, and no other word block, let $Q,m$ be the square sum and maximum over the nine other internal residuals. The [quadratic estimate](../mixed.md#a-quadratic-parity-penalty) applies verbatim to give $4D\le Q+2+4(1-m)^2$ and $m>.7$. These nine coordinates need only their $w$ charges by [the mixed scalar argument](../mixed.md#scalar-conversion).

In particular the sum of preliminary charges is at least eighty. If there are $k$ triple blocks, each has total charge $24-L_j$ with nonnegative loss $L_j$ as in [the one-block cost argument](../block.md#distance-charges-and-loss). The remaining $14-4k$ columns, including heights and any binary columns, each cost $6-L_h$. Thus
$$
 \sum_h L_h+\sum_j L_j\le4.
$$
Word columns lose zero. On each pair select the triangle frame for a triangle or triangle-to-outside comparison in each triple block. On an outside pair with equal frames select that frame. The sum of $\psi$ on such a block is at most $L_j$ by exactly the one-block loss inequalities, valid for either lift. Ordinary columns satisfy $L_h\ge\max_e\psi(t_{eh})$ as before. Hence on comparisons covered in every triple block, the retained nonword internal residuals have
$$
 \sum\psi(t)\le 4-\max_h\{L_h-\max_e\psi(t_{eh})\}.
$$

For $k=0$ use the four successive [parallel profiles](../../line14.md#2-four-scalar-bounds), with binary columns kept fixed as in [the one-block word case](../mixed.md). For $k>0$ use the three successive [triple-block profiles](../block.md#final-cost-functions) with the same charges $f$ for ordinary columns and $b_j$ for each triple block as there. In detail the comparisons covered above admit the following bounds.

* With no word blocks use the [parallel scalar conversion](../../line14.md#2-four-scalar-bounds) on all thirteen internal residuals. Increasing $f$ to $F$ in triple blocks is allowed. Lift choices there are independent, so each charge can take its indicated minimum.
* If word blocks can pay parity themselves, as in the first two rules above, squared costs suffice elsewhere, and $f,F$ dominate squares.
* With exactly one word block crossing classes on this pair, apply [the mixed scalar conversion](../mixed.md#scalar-conversion) to the nine other residuals. The same rational slab check is included for all three triple-block profiles in [the new checker](check.py).

There is one remaining type of comparison. On an outside pair with different frames in some triple block the final charge for that block is four. It pays for parity by itself since $4r^2+4(1-r)\le4$ with $r$ the maximum on any chosen lift there. Use only squared costs on all other blocks. This avoids any need for a $\psi$ bound on the exceptional block.

## Joint finite inequality

The [ordinary-column rounding](../finite.md#common-columns-and-first-filter) now applies unchanged, since the total loss and the exception rule are unchanged. Include the binary columns unchanged among the $14-4k$ cuts. For $k=0$ this gives the parallel contradiction. For $k\ge1$ write $N$ for the sum of those cuts, including the stretched height cut. We get
$$
 \lambda\cdot\left(N+\sum_{j=1}^k b_j-8\mathbf1\right)>0 \tag{1}
$$
for every weight in the current bank $W$, by [strictness on the height column](../../three/README.md#weighted-rounding). Hence (1) holds for each nonzero nonnegative linear combination of the bank as well. If $k=1$ the existing [single-block count](../finite.md) suffices.

Take $k=2,3$. For clarity use the notation of [the finite proof](../finite.md) in each triple block separately. Its six shortest-edge counts $n_j$ determine the vector $X_j$. With $z_j$ admissible for the restriction of $\lambda$ to the local block labeling, let $d_j$ be the six column maxima of formula (4) there. The parity bound gives
$$
 \lambda\cdot b_j\ \le\
 \lambda\cdot X_j-\sum z_j+\tfrac12 n_j\cdot d_j. \tag{2}
$$
This works for any nonnegative $\lambda$, whether or not a member of $W$. Critically the multipliers can be chosen independently per block.

The [checker](check.py) proceeds as follows. Edge indices in global and local order are $01,02,03,04,12,13,14,23,24,34$ numbered from zero. The local-to-global edge permutation for each outside pair is the first induced by a lexicographic vertex permutation taking edge $34$ to that pair.

1. For each of the 126 count vectors (six nonnegative parts summing to four) and each weight in $W$, tabulate an upper bound on the single-block charge. Take the minimum of the crude triangle cap of [the finite proof](../finite.md), (2) for $z=0$, all applicable relabelings of the original single-block certificates in (2), and the four-point bound there when available. Divide by the common divisor when using a scaled certificate, rounding the upper bound up in units of $1/240000$.
2. Enumerate multisets of $k$ outside pairs up to simultaneous vertex permutations. For each, consider every multiset of $14-4k$ cuts. Discard any failing (1) with the crude upper bounds. Then enumerate all triangle mark sums $H_j$, testing (1) using each table's maximum over compatible counts. For survivors enumerate all compatible counts and test (1) with the tables themselves.
3. Identify remaining cases up to simultaneous relabeling and block permutation. To encode a block put $25$ on the outside pair and $5n_{\rm regular}+n_{\rm irregular}$ on each triangle edge, zero elsewhere. The marker determines the triangle so this recovers all counts. Canonicalize by sorting the block encodings and minimizing the tuple of $N$ and the sorted encodings under all vertex permutations.
4. For each resulting orbit, a row of [profile 0](wt0.txt) or [profile 3](wt3.txt) provides a nonzero combination $\lambda$ of $W$ and a separate admissible $z_j$ per block. Verify the orbit list by set equality and test
$$
 2\lambda\cdot\left(N+\sum_j X_j-8\mathbf1\right)
 +\sum_j\left(n_j\cdot d_j-2\sum z_j\right)\le0
$$
by exact maximization for that combination. By (2) this contradicts (1). Simultaneous relabeling preserves the cone of $W$.

Each row gives $N$ (10 entries), outside pair indices (3 entries), count indices (3 entries), a positive number of terms followed by that many (weight index, coefficient) pairs, and six multipliers per block in [the earlier order](../finite.md#final-enumeration). Unused slots for two blocks are $-1$. Weight indices use the lexicographically sorted distinct primitive bank. Count indices use lexicographic sorted four-tuples of bin indices, bins ordered by triangle edge and then regular before irregular. All indices start at zero.

Each profile leaves 110 orbits after step 3. All 220 certificates verify. This proves the claimed interval bound, and [the same counting and construction](../README.md#proof) give the sharp density. $\square$

## Replay

Run the [one-block checks](../README.md#verification), then from repository root run

    venv/bin/python sprint/a17/rotation/multi/check.py

The [replay log](replay.log) lists counts before and after the symmetry reduction. Floating-point optimization was used to find the residual certificates. Verification uses only integers and rational arithmetic. Batched three-term dot products in the zero-multiplier pass have magnitude at most $3\cdot1000\cdot120000$ and fit signed 32 bits. All other array cost arithmetic uses signed 64 bits. The final rows enforce $\sum\lambda\le10^{10}$, $0\le z\le10^{10}$ and the inequalities of the single-block proof. A loose bound on each column expression in scaled units is $15\cdot240000\cdot10^{10}$, with at most twelve columns added, leaving ample range for all other terms.

