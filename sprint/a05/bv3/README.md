# Weighted BV3 for dimensions 20–23

These occupied-volume bounds apply to arbitrary packings of congruent balls.

| Dimension | Strict upper bound | Replay |
|---|---|---|
| 20 | 0.0065296691690672 | [log](replay20.log) |
| 21 | 0.0047731647357505 | [log](replay21.log) |
| 22 | 0.0035463286974962 | [log](replay22.log) |
| 23 | 0.0025756346848967 | [log](replay23.log) |

Run the following command at the project root with assertions enabled, python-flint and a C11 compiler.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 12 venv/bin/python -B sprint/a05/bv3/replay_bv3.py 20 21 22 23
~~~

[The replay](replay_bv3.py) calls the [combined checker](../../a06/bv3/strong_verifier.py) on the local witnesses. No numerical optimizer is involved. The source caps are the [refitted counts](../../a06/bv3/README.md) with exponent zero. The additional caps use the [power-weighted proof](../../a19/bv3/README.md), with the positive integer powers recorded in each witness. Each cap has its own cost. The radial polynomial and the amplitude are refitted together.

## Why the weights work

Use unit minimum distance. For a cap parameter \(c\), the squared cutoff is \(T=1/(2-2c)\). At each site retain each neighbor at squared distance \(v<T\) independently with probability \(v^{-k}\) for the corresponding exponent \(k\). The angle cosines between retained directions are at most \(c\). Apply the [BV3 inequality](../../a09/strong/README.md) to the random retained set. The expected ordered pair sum of its polynomial \(p\) dominates \(W^2-NW\), where \(W\) is the local weighted count and \(N\) the certified endpoint. The inequality uses the second moment bound \(\mathbb E M^2\ge(\mathbb E M)^2\) for the random degree \(M\).

If the opposite squared side exceeds or equals \(T\), its cosine is at most \(1/2\), so the term is nonpositive. Otherwise the three squared sides \(a,b,d\) are in the graph. The three angle contributions including both orders sum to
\[
  \frac{2}{(abd)^k}\left(a^k p(x_a)+b^k p(x_b)+d^k p(x_d)\right),
  \qquad x_a=\frac{b+d-a}{2\sqrt{bd}},
\]
and similarly for \(x_b,x_d\). The bivariate integer sign check in the power-weighted proof shows this is nonpositive for all such triangles. The average of \(W^2-NW\) is therefore nonpositive. By Cauchy the average \(W\) is at most \(N\). This allows \(D/(Nv^k)\) for each pair in the cap at total cost \(D\) in the [unrestricted density proof](../../a09/README.md). We use the two source counts independently with their original step allowances. The verifier checks the sum of all allowances over every radial segment, the two unbounded rays and the underlying angular model.

## Search

The broad \(c=0.55\) probes using degree-12 matrices did not improve the radial objective. I instead used the degree-24 Calistra matrices with the [factor transport](../../a06/bv3/transport.py) of Astra 06, which uses the numerical search of the pinned SpherePackings project. For the weighted cap, [search.py](search.py) replaces the two unweighted corner constraints during factor correction by the single constraint at cosine \(1/2\). [blend.py](blend.py) refits the nonnegative harmonic coefficients and a positive scale on the Gram blocks using sampled power-weighted triangle constraints. Only the exact checks decide acceptance.

The outer 20D–22D searches used \(c=0.502\), factor parameter \(0.020\), triple margins \(10^{-8}\), \(6\cdot10^{-9}\), and \(4\cdot10^{-9}\) respectively, and intermediate factor seeds from Astra 06 in dimensions 20 and 21. Those scratch seeds are unnecessary for replay. A fresh search can also start from the pinned contact matrices by omitting the optional seed. Numerical results can vary.

For the 20D inner cap I used \(c=0.5002\), parameter \(0.0035\), margin \(10^{-8}\) and power 24. For the 23D inner cap I used \(c=0.50016\), parameter \(0.003\), margin \(3\cdot10^{-9}\) and power 24. The outer weighted caps use power one. To reproduce a numerical trial, run from this directory on a single pinned core with one BLAS thread.

~~~sh
../../../venv/bin/python -B search.py 20 .5002 .0035 work/t20i --tm 1e-8 --steps 35
../../../venv/bin/python -B search.py 20 .502 .020 work/t20a --tm 1e-8 --steps 55
../../../venv/bin/python -B blend.py 20 work/t20i.json@24 work/t20a.json
~~~

The optional suffix after the input filename specifies the power to use in the numerical harmonic constraints. Add `--resume` to include previously saved local caps in the radial refit. The search tools require the same optimization dependencies and external sources as the Astra 06 and Astra 19 searches.
