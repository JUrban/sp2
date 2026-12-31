# Which neighbor counts would make a difference?

[Certified starting point](../../../../tapered/README.md) · [Menu](invest.py) · [Search](fit.py) · [Rebuild](replay.sh)

These are **numerical sensitivity tests only**. All new counts in the
table are hypotheses. We fit sampled inequalities and do at most four
passes of separation. No part of the proof of the current bound uses them.
For squared distances $4+x_i$ to one site write
$S(h,k)=\sum_i(1-x_i/h)_+^k$. Each row retains the three
[proved bounds](../../total/README.md) for $k=1$ through width $1/5$.
The new rows use additional bounds $S(h,k)\le B$ as indicated.

| Run | Extra hypotheses $(h,k,B)$ | Last density in search |
|:---|:---|---:|
| [ctrl](x.log) | none | 0.02232771 |
| [a](x.log) | $(4/15,1,7070)$ | 0.02232449 |
| [b](x.log) | a and $(0.3,1,7090),(1/3,1,7170)$ | 0.02232448 |
| [c](y.log) | b and $(0.4,1,7300),(0.5,1,7600),(2/3,1,8200)$ | 0.02232447 |
| [ideal](y.log) | seven optimistic linear bounds up to $(1,1,7600)$ | 0.02230345 |
| [d](u.log) | $(2,4,7300)$ | 0.02232771 |
| [e](z.log) | $(2,4,7100)$ | 0.02210915 |
| [f](z.log) | $(2,4,7000)$ | 0.02192853 |
| [g](u.log) | $(2,4,7200),(2,5,7100),(2,6,7060)$ | 0.02218951 |

The change from ctrl to c is about 0.015 percent. Even ideal buys
only about 0.11 percent. Case e buys nearly one percent with a single
constraint. This suits the [current numerical profile](../../../../tapered/bases.md)
with excess mass near squared distance 4.71. The three moderately
wider tapers in b all vanish there. See also the
[angular score experiment](../density/README.md).

From the repository, run e.g. `bash replay.sh ctrl a` for the
first two comparisons. With no arguments this runs all nine.
The four logs used the groups (ctrl, b, a), (c, ideal), (d, g) and
(e, f). Time and the last digits can vary. A positive entry on a
max line is a sampled violation. Even a negative one leaves the
continuous inequalities and rounding to check.
