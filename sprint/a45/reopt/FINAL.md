# Recovering 5650.31 millionths per center in dimension five

Combining the [most distant middle marks](README.md#marked-comparisons) with more [signed angular tests](../../a44/d5/METHOD.md) gives the finite bound
$$
 \left|\bigcup_{x\in X} B(x,1.3)\right|
 \ge |X| C,\qquad C=1.3^5 V-t_{\rm Li}/2+0.00565031>10.44062215706035,
 \qquad V=8\pi^2/15 ,
$$
for any finite set of centers at separation at least two in dimension five. Consequently the unrestricted packing density is strictly below **0.504164305031836** from the crop alone, or **0.504160271717396** with the [a19 exterior estimate](../../a19/README.md).

## Verification

Run the three commands in [the D5 verification instructions](../../a44/d5/README.md#verification) for the original inputs and exterior estimate. Then run all three commands below from the repository root with assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
venv/bin/python -B sprint/a45/reopt/strong_angles.py
venv/bin/python -B sprint/a45/reopt/lastangles.py
venv/bin/python -B sprint/a45/reopt/final5650.py
~~~

These are the only additional replays needed in this directory. The [first](strong_angles.log) and [second](lastangles.log) verify the angular trials in the table. The [third](final5650.log) verifies the radial rows and graph bounds and checks the final combination by exact rational arithmetic and Arb enclosures. The original D5 proof supplies the free trial at 44, all triangle transfers, cap estimates and underlying Li signs.

## Angular trials

Gains below are in millionths. The first-shell trials at 44 and 45 use the exact rational gains recomputed by the final verifier. The other lower bounds have been rounded down.

| Directions | Whole shells used | Maximum cosine | Tolerance | Gain exceeds |
|---:|---|---:|---:|---:|
|43|[None](../../a44/d5/free43.json)|0.505|0.0054|295|
|44|[None](../../a44/d5/free44.json)|0.505|0.004|357|
|46|[None](../../a44/d5/free46.json)|0.505|0.200|1500|
|44|[First](new44.json)|0.505|0.018|2096.47|
|45|[First](newfirst3.json)|0.505|0.0024|1637.98|
|45|[First and second, extended set](newwide2.json)|0.510|0.0047|3062|
|45|[First and second, near set](both8.json)|0.505|0.00195|4598|

Use the [original shell-selection rules](../../a44/d5/README.md#angular-selection-and-counts), including the factor $45/43$ applied to the free trial at 44 for the corresponding free test on 45 directions. The original light trials for one or two included marks retain the same payment deductions. The graph calculation always uses near directions alone.

## Radial and count argument

Let $m$ count the middle sites with radii in $(2.01,2.28]$. Select the $p=\min(m,4)$ most distant ones as marks. Write their rows in order of increasing radius as $I=(i_1,\ldots,i_p)$. For any chosen incidence in row $i$, the other middle radii belong to the rows remaining after removing one occurrence of $i$, together with rows $0$ through $i_1$ when $p=4$. This last provision covers every unmarked middle site. Thus the [restricted verifier](restricted.py) can compare the same polynomial as in the original [completed squares](../../a44/d5/README.md#radial-and-marked-comparisons) on this union of intervals. The verifier checks the entire allowed cosine interval on every radial box and retains the original radial-slope conditions.

The [first 60 additional rows](larger.json), [next 43](added.json) and [final 29](last.json) supplement the original library. They use degree at most ten. At each mark maximize the bound over applicable tests. Every test uses at most $p$ times the original payment at an incident pair, including the reserved deductions when applicable. Thus averaging these inequalities still allows the single deduction $120\binom p2$ for double counts between marks. The special light trial on 43 near directions and two row-0 marks is a separate comparison.

[The enumeration](combine.py) handles all remaining count cases with the original slope reductions. The limiting case has 44 near directions and no middle directions. Its three terms are
$$
 3068.9634371\ldots+484.8769366\ldots+2096.4780090\ldots>5650.31 .
$$
They come from the radial comparison, the clique estimate and the first-shell angular test. Sum the redistributed terms over the finite packing. The [period-average and unrestricted-density argument](../../a32/local.md) then gives the strict bounds from $V/C$ and $(124999/125000)V/C$.

## Optional searches

[The original numerical search](candidates.py) and [its continuation](latest_candidates.py) explain the optimization in the smaller-gain runs. [The final search](last_search.py) regenerates the last rows or the trial on the first shell of 45 directions. The angular method samples the Gram determinant boundary and refreshes the eigenspaces of the corrected positive matrices. Solver statuses can include numerical failures or iteration limits. The proof uses the saved rational coefficients and independently tests the inequalities on the full legal domain.
