# Would a bound on a narrow angular mean improve the density?

[Possible angular argument](../coupling.md) · [Unrestricted input](../../../../tapered/README.md) · [Earlier comparison](../../density/README.md)

Use the same weights $w_i$ on squared excesses with widths $1/8,3/20,1/5$
and proven upper bounds $7040,7045,7070$. Take $s=8(1/2-t)$ at angular
product $t$ and one of three scores $\sigma(t)$.

* A linear ramp $\max(0,\min(1,1-s/q))$ with $q=1$ or $q=2$.
* A score one up to $s=0.85$, decreasing linearly to zero at $s=1$
  and zero thereafter.

The sampled problem assumes **hypothetically** that
$\sum_{i\ne j} w_i w_j \sigma(t_{ij})\le K\sum_i w_i$ at each width,
in addition to the three proven upper bounds on the sums.
It assigns three free nonnegative prices to those hypotheses.

| Angular score | $K$ | Sampled density |
|:---|---:|---:|
| [Control](10000.log) | 10000 | 0.02232769 |
| [Ramp $q=1$](10000.log) | 515 | 0.02232671 |
| [Ramp $q=2$](520.log) | 520 | 0.02231100 |
| Ramp $q=2$ | 530 | 0.02232571 |
| [Steep decrease](515.log) | 515 | 0.02229840 |
| Steep decrease | 525 | 0.02231497 |
| Steep decrease | 535 | 0.02232222 |

The control should be inactive because $10000>7070$. The observed
decrease even for the strongest of these optimistic tests is about
0.13% relative to the control. The mean before fitting is about 535
for $q=2$ and 553 for the steep score in the
[sampled multipliers](measure.log). A degree-30 spherical linear
program at 7000 contacts alone [allows about 599](lp.log) with
$q=2$ on the angular grid. The weaker score has little effect on
density. This is a reason to prioritize broader widths and shared
structure in the neighborhoods.

Run `python -B measure.py` and `python -B lp.py` for the two diagnostics,
and `bash replay.sh` for the sampled density fits with the same solver
dependencies as in the earlier search. To fit just the strongest test
use `bash replay.sh 515,2,0,0,1`. The first and second arguments of
each comma-separated input are $K$ and $q$. The last is one for
the steep form, ignoring $q$. The intermediate two parameters are
zero in these trials. Each solve uses one common grid, with no
separation or verification step. None of these hypothetical angular
bounds is asserted.
