# Independent audit of the dimension-five crop bound

**Result.** Both [a31's baseline](../a31/README.md) and [the higher surplus](../a31/PLUS.md) pass the independent checks below. [Keeping a further factor in the radial integral](SHARP.md) raises the guaranteed surplus to **$0.0011548$** with the same witnesses. These are strict upper bounds for the supremal packing density.

| Proof | Surplus | Crop alone | With [a19](../a19/README.md) |
|---|---:|---:|---:|
| Original count | 0.000870 | 0.504395245832234 | 0.504391210670268 |
| Refined count | 0.001145 | 0.504381954615335 | 0.504377919559698 |
| Additional radial factor | 0.0011548 | 0.504381480977622 | **0.504377445925774** |

## Reproduce

From the repository root with Python, python-flint and NumPy, run

~~~sh
venv/bin/python sprint/a44/audit.py
~~~

[Full log](audit.log). A replay used about 100 CPU seconds on one core. The default recalculates Li's (D), (P), (T) signs and all extra inequalities. The optional **--quick** mode assumes Li's (P) and (T) and reruns the rest. The checks read the six JSON witnesses in [a31](../a31), the pinned external D5 certificate specified in [core.py](core.py), and the [D5 receipt](../../flags/external/5/endpoint.log) for input consistency. No Python source from a31 or verifier binary from Li is imported. The independent reimplementation combines exact rational and integer arithmetic with Arb balls. The printed floating-point summaries never decide a sign.

For comparison I also replayed **venv/bin/python sprint/a31/plus.py** at b42934b. The output was byte-identical to [its log](../a31/plus.log). The revised code tests the full negative interval for all three ideal projections, including arguments below $-1$, and uses $p=8\cdot10^{-6}$ in the displayed combined result.

The final column invokes the separate exterior theorem. The [D5 a19 replay](a19.log) matched its [archived output](../a19/replay.log). To repeat that portion use

~~~sh
venv/bin/python -c 'from sprint.a19.certify import verify; verify(5)'
~~~

The present audit checks the interface to that theorem. Its geometric proof remains a separate input.

## What was checked

**Certificate and signs.** The data digest, radii, matrix sizes, nesting order, basis endpoint and normalization agree with the archived Li calculation. [The independent proof of (D), (P), (T)](LI.md) includes two useful simplifications. A nonnegative multiple of the separation constraint reduces the number of pair boxes. The triple volume increases with each direction cosine, allowing evaluation at a single angular corner. Hermite interpolation gives a further upper bound for the remaining simplex integral.

**Signs and counting in the crop identity.** At a center, adding the two-point quadratic and all three-point quadratics to the third-order Bonferroni sum gives $t/2+\sum D+\sum P+\sum T$. Subtracting the actual cap union therefore gives the slack identity of [a31](../a31/README.md#accounting) with the additional terms $-\sum T\ge0$. The three-point sum is over ordered triples divided by six. For any one degree, summing over the triple indices removes the symmetrization because relabeling preserves the full sum. For transverse degree zero this gives exactly the ordered anchor term $H^TBH/6$, including both repeated indices. The other degrees are nonnegative by projecting off the anchor and applying harmonic positivity. At zero projected length the positive-degree factor vanishes. All unused Li terms have the right sign independently.

**Transfers.** A payment moves only within a triangle. Two near sides and a middle side allow the near-near corner to finance both near-middle corners. With one near side and two middle sides the two near-middle corners each finance their own payment and half of the middle-middle charge. In all other cases an eligible pair can pay locally using its opposite side longer than $2.01$. The revised [pair tests](refined.py) use the exact cosine range from each opposite-side interval. For the nonedge payments we evaluate the polynomial sum directly above $0.221$, and use monotonicity on $[0.220,0.221]$ where the positive parts turn on. The whole interval below $0.220$ is checked. For the critical middle endpoints $2.06,2.22$ the higher-payment comparisons include equality. All ties of actual shells use the segment starting at the shell radius.

**Row inequalities.** [counts.py](counts.py) and [refined.py](refined.py) verify the full polynomial comparisons by adaptive bisection. The root coefficients come from local powers. The angular comparison includes the anchor at cosine one and exactly 44 other near directions. The row-specific vectors may be chosen separately because their completed squares are evaluated separately. The shift vectors must be common to both rows. Only the sum of their penalty terms uses nonnegativity of the total Gegenbauer sum. The anchor average counts unordered near pairs twice. This gives the factors $45/2$ in front of $R$ in each row and $0.12/45$ for the excess in the averaged bound. The improved degree-two frame bound is below $5.243$ with the verified weights, which are nonnegative on all allowed radii.

**Cliques.** [cliques.py](cliques.py) checks the projected cosine caps, harmonic coefficients and derivative bounds for the two projections, and the final geometric constants. For the ordered four-site estimates the fixed unordered pair of test points admits at most $2\cdot9\cdot8$ tuples. The same bound holds when an anchor-test edge is fixed. Choose its orientation, then the second anchor among at most nine common neighbors, then the last point among at most eight remaining common neighbors of the anchors. Thus each of the five gap terms uses the same multiplicity. For the actual four-clique sum, dividing by 24 is necessary. A vertex belongs to at most $17\cdot9\cdot8/6$ unordered four-cliques and an edge to at most $\binom92$. No point of the crop belongs to six caps by the centroid argument. At multiplicity five a fifth credit needs correction only if every four-subset was credited, which forces a five-clique. Every four-clique has at most seven extensions, so the ratio of unordered counts is at most $7/5$. These counts agree with the original calculations.

**Use of the exterior fraction.** The triangle accounting yields a bound on the sum of cropped volumes. For a periodic packing this bounds the union volume fraction from below by the center density times $C$, by taking large windows. The exterior bound at squared radius $1.69$ supplies an upper bound $1-p$ on that same fraction. This reasoning uses only the mean bound, so it remains valid after transfers. Saturating periodic packings as in [the flag reduction](../../flags/README.md#1-geometric-setup) then gives the stated result for arbitrary packings.
