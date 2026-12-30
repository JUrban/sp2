# Numerical price of wider angular scores

[Earlier induced graph test and normalization](../../marked/density/README.md) · [Cost functions](addon.py) · [Replay](replay.sh)

These runs test **hypothetical** upper bounds on a weighted mean. They
are separate from the [cap theorem](../cap.md). For squared leg length
$4+x$ write $w_h(x)=(1-x/h)_+$. At each center charge an ordered pair
of neighbors $i,j$ the product $w_h(x_i)w_h(x_j)$ times either

* $w_q(x_{ij})$ for squared length $4+x_{ij}$ of the opposite side, or
* $\min(1,(1+8(t-1/2)/q)_+)-\lambda(t-1/2)_+$ for the angular product $t$.

Compare the sum with $K\sum_i w_h(x_i)$. Let the density optimization
use all three choices of $h$ in each row, each with its own multiplier.
The table reports sampled objectives before the final radial replacement.
The control on the same grid is [0.0224235813](../../marked/density/run5.log).

| run | version | $h$ | $q$ | $\lambda$ | $K$ | sampled value |
|---:|:---|:---|:---|---:|:---|---:|
| [1](run1.log) | length | .4, .2, .1 | $h$ | | 520 | .0223992365 |
| [2](run2.log) | angle | .4, .2, .1 | $h$ | 22 | 520 | .0223996088 |
| [3](run3.log) | angle | .2, .1, .05 | .4 | 22 | 520, 518, 516 | .0223967453 |
| [4](run4.log) | length | .4, .2, .1 | $h$ | | 525, 520, 517 | .0223998385 |
| [5](run5.log) | angle | .2, .1, .05 | .4 | 22 | 510, 505, 500 | .0223559833 |
| [6](run6.log) | length | .4, .2, .1 | $h$ | | 510, 505, 500 | .0223534844 |
| [7](run7.log) | angle | .15, .1, .05 | .2 | 20 | 520, 518, 516 | .0223995764 |
| [8](run8.log) | angle | .15, .1, .05 | .1 | 20 | 520, 518, 516 | .0224062899 |
| [9](run9.log) | angle | .15, .1, .05 | .05 | 20 | 520, 518, 516 | .0224141899 |
| [10](run10.log) | angle | .15, .1, .05 | .025 | 20 | 520, 518, 516 | .0224198767 |
| [11](run11.log) | angle | .15, .1, .05 | .02 | 20 | 515, 513, 511 | .0224181178 |
| [12](run12.log) | angle | .15, .1, .05 | .02 | 20 | 525, 523, 521 | .0224235644 |

In rows 7 to 10 only the angular width changes. The sampled gain drops
by a factor of about 6.5. At fixed narrow width in rows 11 and 12 even a
ten-unit change is worth less than .000006 on this grid. The angular
product equals $(r+s-d)/(2\sqrt{rs})$ for the squared lengths $r,s,d$.
These tests use the same extra samples, without a new adaptive grid for
each kink. Values close to the control should be treated as inconclusive.
Reproduce all twelve runs with `bash replay.sh` from this directory.
