# Audit of the six-dimensional finite-star argument

The [original proof](../../a45/README.md) at commit 29ac095, the [degree-ten certificate](../../a45/JOINT.md) at 335b924 and the [degree-eleven certificate](../../a45/INTEGER.md) at 8b0fc7d pass independent verification. Replaying a45's verifier at each revision reproduced the corresponding log byte for byte. [audit.py](audit.py) imports no a45 code. It reads Li's original certificate, the archive receipt and the four rational witness files in a45. Its [saved output](audit.log) includes the witness hashes. The strongest comparison is [the refined degree-eleven argument](LIFT.md).

The alternating rows below give a45's thresholds and the refinements verified here. The proofs of the refinements are [the near-regular comparison](SHARP.md), [integer clique counts](INTEGER.md), and [the lower threshold for nonedge charges](LIFT.md), respectively.

| Gain in volume per center | Crop volume per center exceeds | Density below | With a19, density below |
|---:|---:|---:|---:|
| 0.003000 | 12.911292144812513 | 0.400247529223963 | 0.400215509421626 |
| 0.0030905 | 12.911382644812513 | 0.400244723761343 | 0.400212704183442 |
| 0.003400 | 12.911692144812513 | 0.400235129686405 | 0.400203110876030 |
| 0.0034215 | 12.911713644812513 | 0.400234463233018 | 0.400202444475960 |
| 0.003600 | 12.911892144812513 | 0.400228930205722 | 0.400196911891305 |
| 0.0036138 | 12.911905944812513 | 0.400228502448638 | 0.400196484168442 |

Here the crop bound is on the average for finite sets. The density column follows by taking growing windows, with the packing scaled to minimum distance two. The last column also uses [a19's exterior theorem](../../a19/README.md) at the same $R^2=1.67$, multiplying the unrounded density by $12499/12500$. The D6 numerical replay for that theorem [matched](a19.log), with the geometric argument in a19 retained as a separate input.

Run from the root with the archived Li data available. The default checks every new inequality and Li's diagonal condition. The full command adds the two large original sign conditions in dimension six. The independent [pair](li_pairs.log) and [triple](li_triples.log) traversals passed in all ten unordered radial segment pairs and all three polynomial tails. [LI.md](LI.md) explains the independent algorithms.

~~~sh
venv/bin/python sprint/a44/d6/audit.py
venv/bin/python sprint/a44/d6/audit.py --full
~~~

## Accounting checks

1. Expanding the quadratic forms over ordered indices gives the coefficients in [a45's inequality (1)](../../a45/README.md). In the three-point form the all-equal case contributes $\mathbf1^\top B_{j0}\mathbf1/6$ per site in the shell, two equal indices give the repeated-site polynomial once per unordered pair, and all distinct indices give one symmetric polynomial per unordered triple. In the two-point form the matrix linear term is counted once per site. To form the signed slacks, add the three-cap volume to its polynomial and subtract the two-cap volume from its polynomial. The Bonferroni excess is nonnegative. The original matrix signs and dimensions are checked over the rationals.
2. [paircheck.py](paircheck.py) proves the direct near-pair prices including $W_*$ and the opposite-side restrictions for the transfers. In a triangle of type $NNM$ the single $NN$ corner pays at most $59.009+2\cdot90<240$. In $NMM$ the two $NM$ corners supply $270$, sufficient for three copies of $90$. The other cases need no transfer. Nonexistent corners never incur charges. This step only applies after summing the star bounds.
3. [counts.py](counts.py) checks the marked and radial comparisons independently using cap upper bounds from the left. The harmonic completion of the square uses the unit feature norm at the marked site, with $G_l(1)=1$. Averaging three marked comparisons at $270$ can overcharge at most the three pairs of selected marks, by at most $90$ each. The radial $78$ comparison permits a loss of $1200$ per middle radius. The other two radial comparisons are used only without middle radii.
4. [angular6.py](angular6.py) checks positive definiteness by characteristic polynomials, expands Chebyshev polynomials by the binomial theorem and evaluates repeated arguments directly. It bounds the trivariate kernels on one root cube by exact-to-dyadic Bernstein subdivision, considering both sides of each charge discontinuity. A pair is allocated weight $1-w$ plus at most $77$ copies of $w/77$. The harmonic sum over ordered triples is nonnegative by the projection kernel representation, including coincident sites by continuity. The angular bound and a marked comparison use disjoint charges.
5. [cliques6.py](cliques6.py) checks all projection thresholds, degree and common-neighbor bounds, projected polynomial signs and slope bounds, and the four-cap constants. For the last ordered clique recurrence, fixing a projected pair or an anchor pair leaves at most $2\cdot14\cdot13$ orders. Fixing an incident pair gives the same bound by first choosing the other anchor among its common neighbors. At cap multiplicity five, subtraction is needed only if all five four-subsets were counted, which forces a five-clique. There are at most $12/5$ as many such cliques as four-cliques. Each contributes less than $10^{-6}$ **in millionths**. Multiplicity six would require seven sites including the central one, impossible by the centroid bound $12/7>1.67$.
6. [SHARP.md](SHARP.md) improves the near-regular comparison on the entire three-clique interval. Its residual triangle gain is charged using the exact multipliers in the clique recurrences, with no reuse of the angular allowance. All other cases already exceed the improved target.
7. [joint.py](joint.py) independently verifies the joint degree-ten witness using polynomial interpolation and exact residual enclosures. The cases outside $79$ directions with no middle radii already exceed $3421.5$ by the argument in [INTEGER.md](INTEGER.md). With two marks, mixing $90$ and $270$ equally gives price $180$ per selected mark, hence $90$ per incidence after averaging and at most $90$ overcount on the single shared pair.
8. [lift.py](lift.py) checks the marked comparisons with a radial excess term, the degree-eleven angular witness, and the two polynomial charge schedules beginning at $0.15$ and $0.146$. The [supplementary log](extended.log) shows the weighted clique gains for $77,78,79$ near directions.
