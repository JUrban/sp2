# Two Hadamard blocks and the exceptional three-dimensional reflection

**Proposition.** The [coupled theorem](../../../lead/line/coupled/README.md) remains true with two Hadamard four-spaces $H_1,H_2$ and two common internal axes, retaining the exceptional three-space $T$. In each $H_j$ three of the five layers have a common frame and both other layers have frames different from it, possibly different from one another. Each change of frame there is Hadamard divided by two up to signed permutations. The frames in $T$ are $I$ and $I-\tfrac23J$ with multiplicities three and two. The three partitions may be chosen independently.

## Costs

Assume a forbidden five-layer window of span below $1/2$, and use the definitions and doubling convention of [the coupled proof](../../../lead/line/coupled/README.md#paying-for-the-two-blocks-at-once). Apply the [simultaneous lift construction](../multi/README.md#simultaneous-lifts) with prescribed lifts in both $H_j$. Fix a minimizing residual on a differing $T$ pair before any parity correction. The two common axes and the eight lifted coordinates serve as the ten internal residuals in [the three-dimensional scalar estimate](../../three/scalar.md). The combined parity flip on any of them, or any agreeing $T$ coordinate, is available. The final adjustment of both sites uses a common internal axis.

As in the coupled proof use preliminary costs $w$ in the three common columns (including height) and the two $H_j$, and $w_0$ or the exact squared residual in $T$. The available loss remains
$$
 3\cdot6+2\cdot24+49/3-80=7/3.
$$
Each $H_j$ pays the sum of $p$ on its four coordinates on comparisons within or incident to its distinguished triple, using that triple's coordinates, by the coupled proof's loss inequality. These losses add. Thus, except on the outside pairs, the ten-coordinate $p$ bound with $u$ on agreeing $T$ axes follows just as there. This gives the same final charges $f$ on the ordinary columns and in both $H_j$ (minimized over lifts in the triple frame), and $g$ or exact squared residual in $T$. On an outside pair of either $H_j$ charge that block four. It absorbs parity by $4r^2+4(1-r)\le4$ at its maximum residual $r$, leaving only squared charges elsewhere. The same final bounds therefore hold also on these pairs, including when both blocks have that outside pair.

## Count

Fix the triple in $T$ to be $\{0,1,2\}$. As in [the coupled count](../../../lead/line/coupled/README.md#a-finite-contradiction), simultaneous rounding on the three common columns gives a sum $N$ of three balanced cuts, with
$$
 \lambda\cdot(N+b_1+b_2+c-8\mathbf1)>0
$$
for all 225 weights. Here $b_1,b_2$ are the respective $H_j$ charges and $c$ the $T$ charge.

The [checker](check_coupled.py) uses the [same four bounds on the T charge](../../../lead/line/coupled/README.md#a-finite-contradiction) and the [same two-block enumeration](../multi/README.md#joint-finite-inequality) with the following changes.

1. For a single $H_j$ form a table of upper bounds with a row for each of the 126 shortest-edge count vectors, one column per weight. Use the crude cap, the [formula (4) maxima](../finite.md#capturing-odd-distances) with zero multipliers, and the four-point test, always with $F=f$. On patterns with odd sums use also every choice of multipliers in the [coupled checker](../../../lead/line/coupled/verify.py) under every local relabeling preserving the triple. When a pattern is permuted, use the inverse permutation to pull its weight back to the original pattern.
2. Enumerate unordered pairs of outside edges up to simultaneous relabeling preserving the $T$ triple. There are eleven cases. For each, consider all 220 multisets of three cuts and first screen with the crude bounds on all three blocks.
3. For each survivor, test all four $T$ cases against every choice of the two triangle mark sums. Use the maximum of each $H_j$ table over the compatible count vectors for that block. For any survivors test all pairs of those count vectors with their exact table entries.

All tests finish with no possibilities. The scale $K$ and integer bounds of [the coupled proof](../../../lead/line/coupled/README.md) apply with an additional block of the same size, still well within signed 64 bits. The batched zero-multiplier step uses the smaller weights here and satisfies [the same 32-bit bound](../multi/README.md#replay). This proves the proposition. $\square$

## Replay

From the repository root with NumPy and assertions enabled, run

    venv/bin/python sprint/a17/three/check.py
    venv/bin/python sprint/a17/rotation/coupled/check_coupled.py

The second command includes the block table checks and gives [this output](replay.log).

