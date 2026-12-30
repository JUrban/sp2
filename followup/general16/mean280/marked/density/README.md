# Which widths matter in a density calculation?

[Degree theorem](../README.md) · [Earlier test](../../link/reprice/README.md) · [Search extension](addon.py) · [Driver](replay.sh)

These are numerical tests on a fixed grid. Use the same normalization
as in the earlier test. Here is a consequence of the new theorem that
applies simultaneously to all induced subgraphs. Label the neighbors
in a given shell by any nonnegative $u_i$. Then
$$
 \sum_{i\ne j}\min(u_i,u_j)\,\mathbf1_{|x_i-x_j|^2\le4+h}
 \ \le K_h\sum_i u_i
$$
by integrating the degree inequality for the subsets with $u_i\ge t$
over positive $t$. Test indicator functions of distance intervals,
including intervals away from exact contacts, and weights of the form
$u_i=(1-s_i/h)_+$, with $s_i$ the excess squared leg length over four.

Each row below uses the same extra samples, with 4728 short triangle
constraints after extension. Values are the sampled objectives before
the final radial replacement. The 10000 control receives price zero.
The three widest cutoffs in the last three rows all receive both
a hard and a linearly tapering test at the indicated mean bound.
They are **hypotheses**. The mixed test has cutoff 4.01 on the two
legs and 4.02 on the opposite side, with hypothetical mean bound 530.

| row | assumptions in addition to the earlier five count limits | objective |
|---:|:---|---:|
| [5](run5.log) | control | .0224235813 |
| [0](run0.log) | new proved bounds through 4.002 and 4.01 | .0224235808 |
| [1](run1.log) | also the mixed test | .0224235762 |
| [4](run4.log) | also 530 through 4.04, 4.10, 4.40 | .0224182371 |
| [3](run3.log) | as above with 520 through those widths | .0223987895 |
| [2](run2.log) | as above with 500 through those widths | .0223330393 |

The narrow cuts have negligible effect even though they separate the
[old sampled optimizers](../../link/profile_bands.log). The largest
new price in the 520 row is 1.3664 for the taper to 4.4. The hard cutoff
at 4.1 also has price .2391. This suggests testing scores with a wider
reach, first on the sphere and then allowing unequal radii. Numerical
fits on these grids alone do not prove an improvement.

Run `bash replay.sh` (same dependencies as the earlier test).
