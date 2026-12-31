# Can we reach enough of the diagonal saving?

[Geometric argument](../recover.md) · [Allowance](../longer.md) · [Reoptimization in the density search](../transfer/README.md)

**Numerics.** We patched the [taper search](../../total/search/README.md)
to use the transfer term (3), $U=576$ and the sharper diagonal, at
three linear widths. We held $d_0$ fixed and imposed lower bounds
on the diagonal on a grid up to $1/2$. Here are three **failed**
witnesses. The column labeled estimate comes from the weighted average
on the sampled active points extrapolated linearly in the target
size, ignoring changes in the active set. This number can be too
optimistic. The final column is a positive violation at a refined
triple in the units of the full evaluator.

| Width | Allowance | $d_0$ | Target | Estimate | Violation |
|---:|---:|---:|---:|---:|---:|
| [4/15](a1.log) | 1 | .460 | 7050 | 7051.55 | .000355 |
| [3/10](g.log) | 1.010 | .425 | 7090 | 7067.45 | .00000170 |
| [1/3](b2.log) | 1.023 | .530 | 7180 | 7130.98 | .00000182 |

The first example even dips below the diagonal minimum (0.45988).
The other two are better prospects for a repair. We put that work
on hold given the small effect in the density experiments.
[Another fit](b1.log) at $1/3$ used $d_0=.34$.

Run `bash replay.sh` to apply the [changes](wide.patch) in a
temporary directory, check the saved states and rerun the peak tests.
See [output](test.log). The larger numbers from the fast search
come from positive rescalings. The last three coordinates followed by
the unscaled value on each refined line give the violating point
and the value used above. The patch continues the work using
Alexey Kravatskiy's code under the [same license](../../total/search/LICENSE).
The options BOOST, CAPSIZE, POW are exploratory. Use their defaults
for all three tests.

The [optimizer](fit.py) took its initial data from the
[width .2 witness](../../total/search/fifth/final.npz). The states
used two intermediate fits. With the environment in the script
use $d_0=0$ (FEED), STEP=.54 for 16 iterations at 7090 for width
4/15 and 7140 for width 1/3 with the latter allowance temporarily
increased to 1.30. Then set SMALL=1 for all subsequent runs and
use FEED=.32 for 28 iterations at the same targets with STEP=.44
and .55 respectively. Use this last iterate at 4/15 to initialize
the first two rows and the one at 1/3 to initialize the last.
Use the tabulated parameters with STEP and COUNT equal to
(.48,48), (.64,60) and (.6,52) respectively. The form of invocation
is `python -uB fit.py input.npz 7180 s` for the last row,
producing s0.npz through s51.npz. The saved files enable checking
without these searches.
