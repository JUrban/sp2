# Weighted BV3 for dimensions 20–23

These occupied-volume bounds apply to arbitrary packings of congruent balls. The [joint table](../../a06/bv3/README.md) incorporates further variance corrections to these certificates.

| Dimension | Strict upper bound | Replay |
|---|---|---|
| 20 | 0.0065296691690672 | [log](replay20.log) |
| 21 | 0.0047729972385017 | [log](replay21.log) |
| 22 | 0.0035462457722456 | [log](replay22.log) |
| 23 | 0.0025753135325080 | [log](replay23.log) |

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
and similarly for \(x_b,x_d\). The bivariate integer sign check in the power-weighted proof shows this is nonpositive for the positive powers used here. The source caps with power zero use the unweighted corner test. Summing over sites counts every graph triangle with its three contributions. For a periodic packing one can enlarge the period to ensure every nonzero translation vector has length greater than \(4\sqrt{T}\). The average of \(W^2-NW\) is therefore nonpositive. By Cauchy the average \(W\) is at most \(N\). This allows \(D/(Nv^k)\) for each pair in the cap at total cost \(D\) in the [unrestricted density proof](../../a09/README.md). We use the two source counts independently with their original step allowances. The verifier checks the sum of all allowances over every radial segment, the two unbounded rays and the underlying angular model.

## Search

The initial \(c=0.55\) probes using degree-12 matrices produced no improvement. The successful searches used the degree-24 Calistra matrices with the [factor transport](../../a06/bv3/transport.py) of Astra 06, which uses the numerical search of the pinned SpherePackings project. For the weighted cap, [search.py](search.py) replaces the two unweighted corner constraints during factor correction by the single constraint at cosine \(1/2\). [blend.py](blend.py) refits the nonnegative harmonic coefficients and a positive scale on the Gram blocks using sampled power-weighted triangle constraints. An additional numerical search for stationary points guards against a narrow missed maximum, using a small increase of the scale if necessary. Only the exact checks decide acceptance.

The table lists the extra cap parameters. Each decimal cutoff denotes the nearest binary64 value, stored in the witness as an exact hexadecimal number. Factor parameters and triple margins are search settings. The verifier takes all its input from the certificates and pinned data.

| Dimension | Cosine cutoff | Power | Factor parameter | Triple margin |
|---|---|---|---|---|
| 20 | 0.50020 | 24 | 0.0035 | \(10^{-8}\) |
| 20 | 0.50200 | 1 | 0.0200 | \(10^{-8}\) |
| 21 | 0.50024 | 24 | 0.0040 | \(6\cdot 10^{-9}\) |
| 21 | 0.50200 | 1 | 0.0200 | \(6\cdot 10^{-9}\) |
| 22 | 0.50024 | 24 | 0.0040 | \(4\cdot 10^{-9}\) |
| 22 | 0.50200 | 1 | 0.0200 | \(4\cdot 10^{-9}\) |
| 23 | 0.50016 | 24 | 0.0030 | \(3\cdot 10^{-9}\) |
| 23 | 0.50058 | 1 | 0.0085 | \(3\cdot 10^{-9}\) |
| 23 | 0.50103 | 1 | 0.0140 | \(3\cdot 10^{-9}\) |

I used intermediate factor seeds from Astra 06 for the outer 20D and 21D caps. For dimension 23 each larger cutoff starts from the preceding factor fit. Those scratch seeds are unnecessary for replay. A fresh search can also start from the pinned contact matrices by omitting the optional seed. Numerical results can vary.

To reproduce a numerical trial, run from this directory on a single pinned core with one BLAS thread.

~~~sh
../../../venv/bin/python -B search.py 20 .5002 .0035 work/t20i --tm 1e-8 --steps 35
../../../venv/bin/python -B search.py 20 .502 .020 work/t20a --tm 1e-8 --steps 55
../../../venv/bin/python -B blend.py 20 work/t20i.json@24 work/t20a.json
~~~

The optional suffix after the input filename specifies the power to use in the numerical harmonic constraints. Add `--resume` to include previously saved local caps in the radial refit. The search tools require the same optimization dependencies and external sources as the Astra 06 and Astra 19 searches.
