# Dimension five with a gain of 5663.53 millionths

The [D5 witnesses at `6cf59e8`](../a45/reopt/FINAL.md) give the following improvement. For a finite set $X$ of centers at separation at least two,
$$
 \left|\bigcup_{x\in X} B(x,1.3)\right|
 \ge |X| C,\qquad
 C=1.3^5 V-t_{\rm Li}/2+0.00566353>10.44063537706035,
 \qquad V=8\pi^2/15 .
$$
Here $t_{\rm Li}$ is the bottom right entry of the matrix $M_0$ in [Li's data](../a44/core.py). The unrestricted density is strictly below **0.504163666655735** from the crop alone, or **0.504159633346401** with the [a19 exterior estimate](../a19/README.md).

## Replay

Run the three commands in [the original D5 verification](../a44/d5/README.md#verification) for the Li signs, cap estimates, triangle transfers, regular-triple estimate, graph argument and exterior bound. Then run one additional command from the repository root with assertions on.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 4 venv/bin/python -B -u sprint/a32/reopt_final.py
~~~

[Code](reopt_final.py) and [log](reopt_final.log). The additional replay uses [the original pair checker](../a44/paircheck.py) for two new inequalities. It checks all required radial and signed angular witnesses with the [independent polynomial calculations](reopt.md). It uses the original radial family and all 132 additional trials from [the final reoptimization](../a45/reopt/FINAL.md). No additional numerical fitting is needed.

## Two middle-pair charges

Keep the notation and transfer rules of [the D5 argument](../a44/d5/README.md#triangle-transfers), with all charges in millionths. At a fixed center let $u$ be the cosine between two middle directions. When $u\ge .30$ and the middle rows are $(3,7)$ or $(7,7)$, **130** is available directly from the pair slack $-10^6P$. This holds even if the opposite side is near. The checker uses opposite length at least 2, the entire cosine range $[.30,.62]$, and the following two boxes.

| Radii | Li basis blocks | Accepted or excluded leaves |
|---|---|---:|
| $[2.06,2.14]\times[2.25,2.28]$ | 0 and 2 | 112 |
| $[2.25,2.28]^2$ | 2 and 2 | 8 |

The upper cosine follows from $1-2/2.28^2<.62$. The first box extends block zero by continuity to its right endpoint. At radius $2.14$ the actual row is four, so only the original payment is used there. The second box uses the correct block at $2.25$. For an opposite near side, the two near-middle corners can keep their original payments and omit the former transfer to this middle pair. No other charge changes.

Choose the $p=\min(m,4)$ most distant middle sites and compare each mark with the remaining sites as in [the restricted tests](../a45/reopt/README.md#marked-comparisons). Every ordinary test still uses the original payment of 120, multiplied by $p$, at a charged middle pair incident to the mark. Averaging over the marks uses 240 for a charged pair of selected marks. For either exceptional row pair, the deficit is at most $240-130=110$. If the cosine is below $.30$, the deficit is zero. Thus with $h_i$ marks in row $i$, the total deduction for this step can be reduced to
$$
 120{p\choose 2}-10\left(h_3 h_7+{h_7\choose 2}\right).
$$
The extra 110 for the wide angular trial with two row-zero marks is a separate deduction and is unchanged. For example, four row-seven marks now require 660 in place of 720. This removes the minimum of the [earlier audit](reopt.md).

## Angular tolerances and counts

Use [the signed three-point argument](../a44/d5/METHOD.md) and its original shell choices. The [independent angular checker](reopt_angular.py) verifies the following tolerances on the full admissible sets. All gains are used as exact rationals. The displayed lower bounds are rounded down.

| Directions | Witness | Maximum cosine | Tolerance | Gain exceeds |
|---:|---|---:|---:|---:|
| 43 | [free](../a44/d5/free43.json) | .505 | .0045 | 306.894 |
| 44 | [free](../a44/d5/free44.json) | .505 | .004 | 357.629 |
| 46 | [free](../a44/d5/free46.json) | .505 | .2 | 2000.300 |
| 44 | [first shell](../a45/reopt/new44.json) | .505 | .017 | 2109.722 |
| 45 | [first shell](../a45/reopt/newfirst3.json) | .505 | .0018 | 1646.502 |
| 45 | [both shells, extended](../a45/reopt/newwide2.json) | .510 | .0039 | 3075.656 |
| 45 | [both shells, near](../a45/reopt/both8.json) | .505 | .00109 | 4611.014 |

For 45 near directions with no borrowed matrix use $45/43$ times the free 44-direction gain. The [count enumeration](reopt.py) tests all $n=0,\ldots,46$ and all unordered mark lists. The affine signs extend $n=46$ to larger counts and $p=4$ to any number of middle sites at least four. The smallest gains by mark count are as follows.

| Marks | Near count used | Rows | Gain exceeds |
|---:|---:|---|---:|
| 0 | 44 | | 5663.562 |
| 1 | 45 | 4 | 5663.771 |
| 2 | 43 | 0,1 | 5664.618 |
| 3 | 42 | 0,4,5 | 5663.5306 |
| 4 | 0 | 0,4,7,7 | 5664.496 |

After summing over the finite packing, the triangle transfers give the stated crop inequality. Applying [the periodic and unrestricted-density argument](local.md#passage-to-arbitrary-packings) bounds density by $(1-p_{\rm ext})V/C$, with $p_{\rm ext}=0$ or $8\cdot10^{-6}$. The checker uses rational bounds for $\pi$ from the alternating series in Machin's identity. With gain 5663.53 it verifies both strict upper endpoints and the direction of their last-place rounding.

Using the full rational minimum $5663.5306414621\ldots$ in the same formula gives the slightly stronger strict upper endpoints **0.504163666624759** and **0.504159633315426**, respectively. The last three lines of the replay report this version.
