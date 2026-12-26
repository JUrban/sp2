# Local gain of 5602.47 millionths in dimension five

With the [most distant middle sites marked](README.md#marked-comparisons), additional radial tests and revised angular witnesses give
$$
 \left|\bigcup_{x\in X} B(x,1.3)\right|
 \ge |X| C,\qquad C=1.3^5 V-t_{\rm Li}/2+0.00560247>10.44057431706035,
 \qquad V=8\pi^2/15 ,
$$
for every finite set of centers in dimension five at separation at least two. The density of an arbitrary packing of congruent balls is therefore strictly below **0.504166615174901** from the crop alone, or **0.504162581841980** including the [a19 exterior estimate](../../a19/README.md).

## Verification

Run the three commands in [the D5 verification instructions](../../a44/d5/README.md#verification) for the original inputs and the same exterior factor. Then run both commands from the repository root with assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
venv/bin/python -B sprint/a45/reopt/strong_angles.py
venv/bin/python -B sprint/a45/reopt/final5600.py
~~~

[The angular replay](strong_angles.log) checks the first three bounds below. [The concluding replay](final5600.log) checks the last two, the radial witnesses, the clique calculation, the case enumeration and the endpoint arithmetic. The gain column gives conservative bounds in millionths.

| Directions | Whole shells | Maximum cosine | Tolerance | Gain exceeds |
|---:|---|---:|---:|---:|
|45|[First](newfirst2.json)|0.505|0.0022|1585|
|46|None|0.505|0.200|1500|
|44|[First](new44.json)|0.505|0.018|2050|
|45|[First and second, extended set](newwide2.json)|0.510|0.007|3014|
|45|[First and second](both8.json)|0.505|0.005|4550|

Use the [original angular argument](../../a44/d5/METHOD.md), the original free tests at 43 and 44, and the same selection of shells. For 45 near directions with exactly the first shell available, the final comparison recomputes the unrounded gain from the first witness above. For free tests on 45 directions use the 44-direction value scaled by $45/43$. The [marked comparisons](restricted.py) include the 60 trials from [the previous refinement](larger.json) and [43 more](added.json), in addition to the original trials. All use the same triangular transfers and the original angular price. For any one marked incidence, one can take the largest of the verified gains for its row and the list of selected intervals. Averaging the resulting inequalities then subtracts the same $120\binom p2$ for the pairs of marks.

[The enumeration](combine.py) covers every count with the original slope reductions. The limiting case has 45 near directions and one middle radius in $[2.14,2.18)$. Its gain is the sum of the three contributions
$$
 3154.5703909\ldots+862.6982953\ldots+1585.2083555\ldots>5602.47 .
$$
The terms are the marked comparison, the clique gain and the first-shell angular gain, respectively. All inequalities in the verifier use exact rationals or directed enclosures. Sum over the centers before applying [the period-average and unrestricted-density argument](../../a32/local.md).

## Optional numerical search

[The search code](latest_candidates.py) continues [the lower-gain search](candidates.py). Run it with the argument `rows`, `first44`, `wide` or `both` and a fresh output directory. The radial search uses only the saved descriptors. One useful reuse occurs with four marks when row 7 is present. A trial verified even with every other middle interval allowed can be used again for a more restricted list. The angular search refreshes the active eigenspaces and carries forward cuts from the previous trial, with extra samples on the Gram determinant boundary. Solver statuses can include numerical failures or iteration limits. The proof uses the saved rational coefficients and checks the full legal domain independently of the floating-point search.
