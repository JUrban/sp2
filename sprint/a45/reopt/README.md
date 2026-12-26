# Recovering more of the local gain in dimension five

The [D5 cap and angular argument](../../a44/d5/README.md) admits a local gain greater than **5300 millionths**, improving on the [5016.60 obtained with the earlier witnesses](../../a32/local.md). With the same external hypotheses the density bounds are

| Crop alone | With the [a19 exterior estimate](../../a19/README.md) |
|---:|---:|
| 0.504181221621776 | **0.504177188172003** |

These are strict upper bounds for unrestricted packings. They use the period-average exterior estimate only after summing the redistributed savings.

## Verification

Run the three commands from [a44/d5](../../a44/d5/README.md#verification) with assertions enabled and the pinned Li data. Then run the following from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 venv/bin/python -B sprint/a45/reopt/prove.py
~~~

[The additional verifier](prove.py) imports the original checkers. It rechecks the matrices, regular triple estimate, graph inequalities, all original radial rows, and all changed angular comparisons. It uses the original free angular bounds at 43, 44 and 46, triangle payments, and cap estimates as inputs. See [the replay](proof.log). All comparisons in the proof are rational, integer or Arb computations. The decimal expressions in the log serve only for display.

## Marked comparisons

Use the same charges, bands, mark rows, and notation as in the [original derivation](../../a44/d5/README.md#radial-and-marked-comparisons). Let $p=\min(m,4)$. If $p>0$, mark the $p$ **most distant** middle sites, breaking ties arbitrarily. Write $I=(i_1,\ldots,i_p)$ for their rows, in order of increasing radius.

For one chosen incidence of row $i$ we may restrict the comparison with the other middle sites as follows.

* Remove one occurrence of $i$ from $I$. Include all the remaining rows.
* When $p=4$, include also all rows from $0$ through $i_1$. These contain every unmarked middle site by the choice of marks.

Thus the new comparison is valid even if $m$ exceeds four. The [additional tests](restricted.py) replay the [new radial witnesses](restricted.json) on this union of intervals. For $p=1$ the previous checker already omits all other middle sites, and the new coefficients use degree eight. For $p>1$ the degree is six or eight. On the marked radius the code checks the full test at cosine one. It bounds every other site on its full allowed cosine range, with payment $p$ times the original bands. The signs of the radial slopes agree with those required in the original count argument.

Choose the strongest applicable tangent separately at every mark, using the old or the new witnesses. Each such comparison charges at most the ordinary pair payment times $p$. Averaging over marks and subtracting $120\binom p2$ therefore still covers every double count. The special light trial with $n=43$ and $I=(0,0)$ remains a separate option with its original pair deduction. There is no mixing of the light and full prices within that trial.

## Angular comparisons and conclusion

The [signed three-point test](../../a44/d5/METHOD.md) and its regular-triple tolerance of 0.15 are unchanged. The new two-shell witness on the near set was obtained by refining the corrected PSD matrices and including boundary samples where the Gram determinant vanishes. The exact angular checker treats the full admissible set, independent of the sampling procedure.

| Directions | Whole shells | Maximum cosine | Tolerance | Gain exceeds |
|---:|---|---:|---:|---:|
|44|First|0.505|0.030|1746|
|45|First|0.505|0.010|1293|
|45|First and second, extended set|0.510|0.007|2804|
|45|First and second, [new witness](both4.json)|0.505|0.0032|4261|

[Enumeration](combine.py) uses the precise rational gains from these four comparisons. The free 45-direction bound is $45/43$ times the free 44-direction bound. As before, radial slopes reduce $n\le42$ to 42 and $n\ge46$ to 46, with the angular and clique tests on a chosen set of 46 when needed. For $p=4$ the two nonnegative slopes allow $n=0$, $m=4$, without angular or clique gains. At $n=44$ with no middle site the combined gain exceeds 5300 by only 0.009, so it matters to retain the unrounded lower bounds.

Consequently the finite crop lower bound per center after summing is
$$
 C=1.3^5 V-t_{\rm Li}/2+0.0053>10.44027184706035,\qquad V=8\pi^2/15 .
$$
Apply the [finite-window and periodic argument](../../a32/local.md) with $p=0$ or $p=8\cdot10^{-6}$ to obtain the stated strict ceilings from $(1-p)V/C$.
