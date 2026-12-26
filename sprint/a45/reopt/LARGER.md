# A gain of 5500 millionths in dimension five

Further optimization with the [same mark selection and angular argument](README.md) gives the finite lower bound
$$
\left|\bigcup_{x\in X} B(x,1.3)\right|
\ge |X| C,\qquad C=1.3^5 V-t_{\rm Li}/2+0.0055>10.44047184706035,
\qquad V=8\pi^2/15 ,
$$
for any finite set of centers in dimension five at separation at least two. The unrestricted density is strictly below **0.504171563414197** from the crop alone, or **0.504167530041690** with the [a19 exterior estimate](../../a19/README.md), using the [period-average derivation](../../a32/local.md).

## Replay

Run the three commands in [the D5 verification instructions](../../a44/d5/README.md#verification) for the original inputs and the same exterior factor. Then run both commands from the repository root with assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
venv/bin/python -B sprint/a45/reopt/common_checks.py
venv/bin/python -B sprint/a45/reopt/final5500.py
~~~

[The first replay](common_checks.log) compares the new [marked tests](larger.json) on their restricted intervals and checks three angular gains. [The second](final5500.log) rechecks the radial tests, checks the two remaining angular gains, and combines them with the graph bounds. The table gives conservative lower bounds in millionths. The original free angular trials at 43 and 44 are used unchanged, including the averaging formula $45/43$ at 45.

| Directions | Whole shells | Maximum cosine | Tolerance | Gain exceeds |
|---:|---|---:|---:|---:|
|46|None|0.505|0.200|1500|
|44|First|0.505|0.013|1971|
|45|[First and second, extended set](newwide.json)|0.510|0.0065|2922|
|45|[First](newfirst2.json)|0.505|0.008|1500|
|45|[First and second](both7.json)|0.505|0.0045|4448|

The counts, transfers and case choices are exactly those in the [5300 proof](README.md). The larger family of radial polynomials now includes degree ten. When all four selected middle rows are 7, the extra unmarked sites may range over every middle interval. The verification explicitly includes them all. [The finite enumeration](combine.py) uses the strongest allowed comparison at each incidence and checks the lower bound after averaging and all deductions.

## Optional search

[The numerical search](candidates.py) extends [a44's search](../../a44/d5/SEARCH.md). Use one of the arguments below and a fresh output directory for each run.

~~~sh
venv/bin/python -B sprint/a45/reopt/candidates.py rows /tmp/reopt-rows
venv/bin/python -B sprint/a45/reopt/candidates.py first /tmp/reopt-first
venv/bin/python -B sprint/a45/reopt/candidates.py wide /tmp/reopt-wide
venv/bin/python -B sprint/a45/reopt/candidates.py both /tmp/reopt-both
~~~

The radial search reads only the trial descriptors from the archive and solves for the coefficients anew. The angular search starts at the old first-shell and wide-shell witnesses or the [5300 two-shell witness](both4.json). It samples the Gram determinant boundary via $x=yz\pm\sqrt{(1-y^2)(1-z^2)}$, retaining cuts with significant dual multipliers as the eigenspaces are refreshed. Numerical status codes and sampled peaks do not certify bounds. Solver results can vary, and the proof uses the archived rational witnesses with exact polynomial checks on every admissible triple.
