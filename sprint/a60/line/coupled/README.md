# Audit of one or two Hadamard blocks coupled to a three-space in 14D

**Verdict.** I find no gap in the [H+T proof and checker](../../../lead/line/coupled/README.md) at `0c0c103` or the [H+H+T extension](../../../a17/rotation/coupled/README.md) at `24ee148`. The [independent count](count.cpp) and [mesh calculations](mesh.hpp) give the same four worst values in the first case, including 16 ties after fixing a triangle and ordering its pattern. In the second case the independent count has maximum minimum zero in 79,990,848 tests after filtering. Thus the strictness in both proofs is material.

The [strict span gap](gap.md) goes further. In all three cases $T$, $H+T$, $H+H+T$, span at most $\sqrt{1+10^{-6}}/2$ is impossible. It uses near equality in the three-point bound for both outside vertices. The [binary-word extension](words.md) allows arbitrary partitions on up to two half-integral four-spaces.

## Lift choices and parity

Use a single fixed representative per shift for the entire argument. All statements about arbitrary frames on edges can be applied to that representative. In the triple's frame of each $H$, an integer translation on the other endpoint contributes a doubled vector with either all entries even or all entries odd. Both options occur. A nearest integer translation in the selected frame then yields the prescribed circular residuals, up to sign. This works independently for all $H$ and for the exact sum in the differing $T$. On an agreeing $T$ pair, the three axes instead admit ordinary rounding. Each resulting squared bound applies to the actual infimal distance, without any requirement that the selected lifts realize its minimum.

There is only one parity to correct first, the sum modulo two of the two integer translation parities. Changing a single coordinate on its chosen rounding endpoint achieves this. This preserves the prescribed lift modulo two even when that endpoint differs from one block to the next. With parity sum even, simultaneous toggling of both parities on one of the common axes makes both even, preserving the difference. There are six common internal axes for H+T and two for H+H+T. Hence $c+Q+4(1-m)$ works with the prescribed ten coordinates of [the scalar estimate](../../../a17/three/scalar.md), plus the three agreeing axes of $T$ if present. Taking minima independently over the allowed choices in each $H$ is legitimate. In particular no averaged choice of integer parities is needed.

For the final outside-pair charge four in any $H$, round in either endpoint's frame and put the parity correction in that block. The bound $4r^2+4(1-r)\le4$ holds throughout the closed unit interval. Any other block can simultaneously take its least squared charge, including a second outside-pair block. This bypasses needing a loss bound on any outside pair.

## Loss and weights

At the preliminary stage $p$ has maximum $8/17$ at $1/2$. Symmetry, concavity and zero endpoint values give subadditivity modulo one by the chord inequality and reflection. In particular sums of $p$ in triple-frame coordinates are pseudometrics on the five labels. The numerator quadratic in the identity for $1-w(1-r)-p(r/2)$ decreases to 68 at one and all denominator factors stay positive. For a common outside frame the odd part transforms to integers, because each row of its relative half-sign matrix has four entries. Thus a quarter of the outside pair's triple-frame $p$ sum is paid even in this case. When the two outside frames differ the crude loss two suffices.

The path argument uses disjoint mixed losses. When two paths use the triangle loss, the sum of their required quarters is bounded by half the larger of the two triangle-edge $p$ sums. The triangle loss pays this. This controls each selected edge separately. Adding the corresponding bounds over different blocks gives precisely the preliminary allowance $7/3$, since each $H$ replaces four columns of total budget 24. The scalar estimate was checked independently in the [earlier audit](../README.md#exceptional-single-32-split), including the differing-$T$ exact residual and the three-point theorem at threshold $3/8$.

For the $T$ bound with a designated small edge of weight $w$, the crude cap can be diminished by $(3-3/8)(w-\min w_i)$. Indeed if $w$ is a least triangle weight, the maximum puts three on each other edge. Otherwise the best linear allocation subject to the known upper bounds and sum cap gives that diminution. In the other case the three-point theorem applies in the coordinate system of the triple with each outside vertex independently as origin. With $S$ the triangle sum, the available total deduction uses
$$
 (6-S)+(S-16/3)_+\ge2/3.
$$
This gives the stated minimum-weight saving. No coupling of the two outside vertices needs to be assumed.

All weights have nonnegative entries and positive value on every balanced cut. On an edge of positive weight with nonzero height gap stretching gives strictness. If there is no such edge, that weight's exact height cost is zero and its height cut has positive cost. Thus either possibility suffices. This remains true for complete graphs on just four labels, and when all five heights coincide.

## Independent finite verification

For the parity inequality, on a set of odd size the signed twos used to approximate the terms have sum of magnitude at least two. The error in the sum is at most the sum of the deficits. Apply this to $u_i+u_j$ wherever the mark is zero and $u_i-u_j$ wherever it is one, with odd counts in both sets. Include the other terms by reverse triangle inequality, then average the two lower bounds. This gives (3) of [the finite proof](../../../a17/rotation/finite.md#capturing-odd-distances). Formula (2) there follows from twice a minimum being the sum minus the absolute difference. Together these imply the upper bound with incidence-limited multipliers. The four-point test switches the one irregular mark only in the parity inequality. Since $G(1)=2-G(0)$ this adds exactly the permitted two units per outside vertex before multiplier scaling. The original marks are retained in the integer baseline.

I reconstructed the mesh by intersecting the six families of lines directly using determinants, in phase units $1/240$. The right sides in those units are divisible by 12, and $[-960,960]$ covers all six forms on the rectangle. All determinants divide six. The 1693 vertices include 951 with regular status, allowing overlaps on the status boundaries. These boundaries and shortest-edge ties are among the lines. The line list is sufficient because:

* For fixed triangle coordinates, stars have period one. Every break in the fourth phase comes from a grid knot relative to a triangle point or a midpoint modulo $1/2$. The midpoint claim follows from strict increase and reflection of $F(t)-F(1-t)$, also when a zero relation holds identically.
* Substituting any such phase into any other break equation gives an identity, an impossible constant or one of the six lines with right side on the stated grid. The candidate values are affine on each closed cell. Thus the maximum over candidates is convex there and summing the maxima for the two stars preserves convexity. A maximum is attained on the listed vertices.
* At a vertex all triangle phases are even integers in the chosen units. Instead of the 66 candidates of the original checker I test every one of 240 integral star phases modulo one. For each pair I use $G=1-(-1)^c\operatorname{sign}(u_i u_j)\min(|u_i|,|u_j|)$. Every four-point inequality is tested at all these positions.

The standalone checker generates all 225 weights and balanced cuts, computes star maxima with an exact integer cache, tests multiplier support and incidence inequalities, and minimizes each resulting upper bound for each weight and each block independently. The coefficient $K=86,400,000$ converts an unscaled weighted cost to integers. With phase costs scaled by 120000 and weights scaled by 40, each single-column maximum contributes nine times its stored value to this bound. The multiplier subtraction is $18\cdot120000\sum z$. No quotient rounding is needed. The run with overflow trapping passes. In particular no external numerical solver or import from either checker is used here.

For H+T fix the first triple to $012$ and sort its three mark sums, which is possible because vertex relabeling induces every permutation of the three triangle edges. Include all ten placements of the $T$ pair. There are 2145 surviving cut multisets counted with those placements and 34 regularity-count assignments over all four sorted patterns. The four $T$ bounds give $2145\cdot34\cdot4=291720$ checks.

For H+H+T fix and order the first $H$ as above. Include every placement of the second $H$ and $T$ independently, and all 126 assignments on the second $H$. This differs from fixing $T$ and classifying the pairs of $H$ placements. Of $220\cdot100$ placement and cut choices, 4668 pass the coarse caps. For each of $4668\cdot34\cdot126\cdot4$ cases the inner loop may terminate as soon as the minimum is nonpositive and can no longer increase the recorded worst value.

In the [a17 extension checker](../../../a17/rotation/coupled/check_coupled.py), the permutation indexing is consistent. Writing the permuted triangle data as $H'_e=H_{p(e)}$ pulls the weight back to $w_{p^{-1}(e)}$. The count bins must use the forward permutation of the precomputed maxima, as in the code. Taking maxima over all compatible counts before the second screening only weakens each weighted constraint. The eleven layout orbits suffice because the $T$ triple is fixed and its four cost cases are permuted as a set.

## Endpoint stability

The [height estimate](../height.md) extends to either coupled theorem under the hypothesis up to the corresponding span. The preliminary scalar inequalities apply to **each prescribed choice of lifts** with the same perturbation $\eta$ as in that proof. The pair demands lose at most $2\eta$ and the preliminary loss allowance increases to $7/3+20\eta$. The path estimates do not change. On the final charges use the single-block scalar check and allow $42\eta$ per edge. An outside pair paid via four on its $H$ loses only $\eta$. Use the exact squared height differences and the balanced height cut of the height proof. All the weights here are in its exceptional single-block bank. If the second largest normalized endpoint depth exceeds $50000\eta$, the weighted height gain is strictly above $72\cdot42\eta$, restoring strictness in every row of either count. This proves the claimed bound, including at the exact endpoint where at least four occurrences are on the two endpoints together.

## Replay

From the repository root with assertions enabled, the logs are [original H+T](replay.log), [original H+H+T](replay_hht.log) and [independent](independent.log).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 9 venv/bin/python -B sprint/a17/three/check.py
taskset -c 9 venv/bin/python -B sprint/lead/line/coupled/verify.py
taskset -c 9 venv/bin/python -B sprint/a17/rotation/coupled/check_coupled.py
taskset -c 9 g++ -std=c++17 -O3 -march=native -Wall -Wextra -ftrapv sprint/a60/line/coupled/count.cpp -o sprint/a60/line/coupled/count
taskset -c 9 sprint/a60/line/coupled/count
taskset -c 9 sprint/a60/line/coupled/count near
taskset -c 9 venv/bin/python -B sprint/a60/line/coupled/constants.py
~~~
