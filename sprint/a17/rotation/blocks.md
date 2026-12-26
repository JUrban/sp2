# Sharp density for independently rotated blocks of dimension at most four

**Theorem.** In $\mathbb R\times\mathbb R^{13}$ pack complete disjoint layers
$$
 \{h_i\}\times(x_i+U_iD_{13}),\qquad
 D_{13}=\{z\in\mathbb Z^{13}:\textstyle\sum z_j\in2\mathbb Z\},
$$
at minimum separation $\sqrt2$. Allow arbitrary shifts, arbitrary heights including repetitions, and a common orthogonal decomposition of the internal space into subspaces of dimensions at most four. Each $U_i$ consists of orthonormal bases of these subspaces, chosen independently for each layer and subspace.

Every interval of length strictly less than $1/2$ contains at most four occurrences. The sharp upper number density is **four**, equivalent to center density **$1/32$**.

The decomposition need only exist locally for each five occurrences of span below $1/2$. In particular the result allows arbitrary real rotations and reflections within the blocks. General orientations in thirteen dimensions remain outside the scope of this argument.

## 1. Why only a few blocks need special treatment

Suppose five layers fit in a window of span below $1/2$. Double all coordinates and stretch the doubled heights slightly, keeping their span below one. For each of the ten pairs write $v$ for the stretched height difference and $D$ for the infimal squared internal distance **before** doubling. Thus
$$
 7<4D,\qquad 8\le4D+v^2,
$$
the second inequality strict for unequal heights. Throughout, frames within a block are identified up to signed permutations.

Every pair shares at least one internal axis. Indeed on a pair with no shared axis, [averaging the second grid against the first](../../../geometry/line13/README.md#1-five-sets-of-coordinate-axes) gives $D\le13/8$. The argument there works in thirteen dimensions since $D>7/4>6/5$ and the only unit vectors in $D_{13}^*$ are coordinate vectors.

When four layers agree on a block, align the fifth frame there as well, leaving its shift fixed. On each affected pair, transfer the fifth layer's integer translation in the new block to the other layer with opposite sign, setting the fifth layer's block translation to zero. This realizes the new difference using old frames. The two translation parities change together and can be restored by a simultaneous translation along an originally shared axis. Thus this replacement preserves separation, and can be repeated. Remove from each block the axes now common to all five frames. All further references to varying blocks concern the remaining spaces.

On a pair charge $t$ for each of its shared axes, where $t\in[0,1]$ is the circular distance of doubled offsets modulo two. For a block left after removing **that pair's** shared axes, charge the following upper bound on the squared residual to the sum of the two doubled integer grids, prior to correcting parity.

| Dimension | Relative frame on the remaining axes | Charge |
|---:|---|---:|
| 2 | [Any](../../lead/line/README.md) | $2/5$ |
| 3 | $I-\tfrac23J$, $J$ all ones | $11/9$ |
| 3 | [All others](../../lead/line/three.md) | $5/6$ |
| 4 | Hadamard matrix divided by two | $2$ |
| 4 | The [order-five exception](../../a53/four/cost.md) | $36/25$ |
| 4 | [All others](../../a53/four/cost.md) | $4/3$ |

These charges together dominate $4D$. The point is that rounding to integer grids on all blocks leaves just one combined parity to correct, since both parities can then be adjusted together on the shared axis. A flip at maximum residual $m$ costs $4(1-m)$. The slack between squares and $t$ on the shared axes, together with savings in exceptional blocks, suffices. See the [proof through dimension three](../../lead/line/blocks.md#a-budget-on-a-single-pair), [four-space extension](../../a53/four/README.md#pair-costs) and [Hadamard extension](../../a53/four/mixed.md#incidences-and-losses). In particular on a Hadamard comparison a nearer lift has coordinate magnitudes summing to at most two and hence costs at most $2m$.

For an axis occurring in $s$ layers the total of its $t$ charges is at most $\lfloor s^2/4\rfloor$, by taking a random semicircle cut. Charge the stretched heights by $v^2\le v$, totaling at most six. For each varying block of dimension $d$ take the loss to be $6d$ minus its aggregate upper bound obtained using the shared-axis counts and the table above. The total loss is strictly less than
$$
 14\cdot6-10\cdot8=4.
$$
Indeed common columns cost at most six apiece. Either some pair gives strictness by stretching, or we can save all six on height.

## 2. Classification by loss

Call a four-space **pure** if every two distinct frames on it are related by a Hadamard matrix divided by two. Relative to one fixed frame there are exactly two such neighbors. The eight sign lines with all coordinates of magnitude $1/2$ split by parity of the number of minus signs into two orthogonal bases, and lines across the two bases have absolute inner product $1/2$. Consequently after the replacement step only the following pure cases occur.

* A **primary** has a frame occurring three times, on sizes $3+2$ or $3+1+1$.
* A **supplement** has sizes $2+2+1$.

The aggregate upper bound is at most 24 in both cases. In a primary the triple costs at most eight, the six comparisons from it at most twelve, and the last pair at most four. In a supplement two same-frame pairs cost at most eight together and the other eight pairs at most sixteen. Thus the loss is nonnegative, with no strict saving required.

Two particular types of blocks outside this pure class will be used below.

* $T$ is a three-space on sizes $3+2$ with change of frame $I-\tfrac23J$.
* $F$ is a four-space on sizes $2+2+1$ of type HDO in the [four-dimensional incidence table](../../a53/four/mixed.md#incidences-and-losses). In class order $R,S,V$ with sizes $2,2,1$, the comparison $RS$ is Hadamard, $RV$ has one shared axis and extra charge $11/9$, and $SV$ has no shared axis and charge $4/3$. The type records the bounds being used even if an individual cost is smaller.

Here is the complete reduction for varying blocks other than primaries and supplements.

| Block | Loss at least | Justification |
|---|---:|---|
| Plane | $18/5$ | [Plane counts](../../lead/line/README.md#aggregate-budget) |
| $T$ | $5/3$ | $18-9-6(11/9)$ |
| Other three-space on two classes | $4$ | $18-9-6(5/6)$ |
| Three-space on three classes | $3$ | [Three-class table](../../a53/three/README.md#budget) |
| Three-space on at least four classes | $4$ | [Four and five classes](../../a01/three/README.md) |
| Four-space without Hadamard pairs | $3$ | [Axis-incidence count](../../a53/four/README.md#axis-incidence-in-one-four-space) |
| $F$ | $17/9$ | $4-19/9$ |
| Other nonpure four-space with a Hadamard pair | $7/3$ | [Mixed incidence count](../../a53/four/mixed.md#incidences-and-losses) |

Each of these blocks loses at least $5/3$. Thus there are at most two of them. With two, neither can lose $7/3$ or more, leaving only $T+T$, $T+F$ and $F+F$.

## 3. Excluding the cases

All arguments below are local to the same five occurrences. In particular no alignment between the layer partitions in different blocks is required. The common step is to bound the stretched separation on all ten pairs by scalar costs, then replace continuous columns by binary cuts simultaneously for selected weights on the pairs. A balanced cut means the indicator of crossings of a two-versus-three partition. The [parallel theorem](../line14.md) gives the underlying circle and rounding method.

**Only pure blocks vary, or none vary.** Apply [the simultaneous four-space proof](multi/README.md). Each supplement contributes four fixed balanced cuts from the words
$$
 (0000,1111),\qquad (0011,1100),\qquad 0101.
$$
They give distance four within the two pairs and two across classes. On a primary the triple is treated in its own coordinates. A mixed comparison permits two lifts with complementary residual magnitudes in those coordinates. Their minimum gives an extra inequality when some triangle edge is marked long an odd number of times, by [the parity calculation](finite.md#capturing-odd-distances). With one primary use the [single-block count](finite.md#final-enumeration), and with two or three use the [joint count](multi/README.md#joint-finite-inequality). Prescribed lifts can be chosen independently because the combined parity correction is made only after fixing all of them. With no primary, the binary columns and ordinary cut rounding give the parallel contradiction.

**Some other block varies, with no primary.** First suppose there is no supplement either. A plane or three-space alone is handled in the [smaller-block theorem](../../lead/line/blocks.md). This includes the $T$ case via the [eleven-column estimate](../three/README.md) and [elementary three-point inequality](../../a01/three/analytic.md). For one four-space use the [non-Hadamard proof](../../a53/four/README.md) or [mixed proof](../../a53/four/mixed.md). For two varying blocks use [the two-triple proof](../../lead/line/double.md) on $T+T$ and [the mixed double proof](../../a53/four/double.md) on $F+T$ or $F+F$.

These proofs still apply in the presence of supplements by [the supplement estimate](../../a53/four/supplement.md). The binary columns replace their charges after accounting for parity. In particular two differing supplements can pay a full parity flip from their combined allowance of four. With just one differing supplement and no other supplement the quadratic parity penalty on its two complementary lifts supplies the scalar bound needed in each case.

**A primary and some block other than a primary or supplement vary.** The detailed [primary-block proof](../../a53/four/primary.md) covers every such case except two primaries with a single $T$. To make the division explicit, omit supplements in the next table and count primaries separately.

| Other blocks | Primaries | Argument |
|---|---:|---|
| One $T$ | 1 | [Coupled three- and four-space count](../../lead/line/coupled/README.md), with [the scalar supplement adjustment](../../a53/four/primary.md#2-scalar-profiles) if needed |
| One $T$ | 2 | [Two four-spaces with one triple](coupled/README.md) |
| One plane, one other three-space, or one nonpure four-space | 1 or 2 | [Primary estimates and even patterns](../../a53/four/primary.md#4-all-even-patterns), plus [the odd-pattern count for $F$](../../a53/four/primary.md#5-one-odd-pattern-and-remaining-block-f) |
| $T+T$, $T+F$, $F+F$ | 1 | [Primary estimates for two remaining blocks](../../a53/four/primary.md#4-all-even-patterns) |

For the last two rows the prescribed primary lifts enter the scalar estimates like common coordinates on each pair. The [loss comparison](../../a53/four/primary.md#1-treating-prescribed-lifts-as-common-coordinates-on-a-pair) bounds their scalar error, so the [even triangle patterns](../../a53/four/primary.md#4-all-even-patterns) can be replaced by four balanced cuts per primary with controlled errors. The available loss excludes odd patterns except in the single $F$ row, where the direct weighted check applies. The first two rows, each with a single $T$, instead use the exact column bounds for each primary with the same bank of 225 weights and a geometric bound on the $T$ triangle and mixed comparisons. In the case with two primaries the three ordinary columns include height. Both four-space charges are tested against the same three cuts and the same $T$ bound. This is the last missing combination. The dimensions preclude any further cases.

## 4. Density

The window claim follows. Every half-open interval of length $1/2$ contains at most four occurrences since any five in it have strictly smaller span. Thus an interval of length $L$ meets at most $8L+O(1)$ layers. Each contributes at most $(L+O(1))^{13}/2$ points in an internal cube of side $L$, by covolume two and the orientation-independent diameter bound for a rotated fundamental tile. The resulting upper number density is four, and multiplication by $(\sqrt2/2)^{14}$ gives center density $1/32$. The [common-frame construction](../../../geometry/unions.md#layer-extension-with-a-common-grid-in-dimensions-1416) achieves this with four layers every half-unit. $\square$

## Replay

From the repository root with Python and NumPy in `venv`, a POSIX shell and a C++17 compiler available as `g++`, run

    sh sprint/a17/rotation/replay_blocks.sh

The [replay script](replay_blocks.sh) stops on a failed check. It uses Python assertions, exact integer or rational comparisons, and the same C++ compilation options as [the four-space replay](../../a53/four/replay.sh). It compiles into a temporary file and removes it on exit. The [combined transcript](blocks.log) lists each check by path.

* The common and smaller-block checks include [the baseline cut lemma](../cover13.md), [the parallel count](../line14.md), [the eleven-column check](../three/README.md) and [the two-triple check](../../lead/line/double.md). The three-point step uses [the analytic proof](../../a01/three/analytic.md).
* The four-space incidence, scalar, star and supplemental checks include all scripts and both C++ checks of [the four-space replay](../../a53/four/replay.sh).
* The remaining checks are the [single](README.md#verification) and [multiple](multi/README.md#replay) pure-block proofs, followed by the coupled $T$ checks with [one](../../lead/line/coupled/README.md#replay) and [two](coupled/README.md#replay) primaries.

These are computer-assisted mathematical proofs. The replays verify the finite claims. The reductions to those checks are given in the linked arguments.

