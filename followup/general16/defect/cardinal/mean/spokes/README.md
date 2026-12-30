# One occupied site and forces on every shell

[Ten-page proof](spokes.pdf) · [LaTeX source](spokes.tex) · [Plan](plan.md) · [Underlying positive weights](../README.md)

Use minimum distance two. Fix Barnes–Wall or any periodic reference with the same density and even squared distances, including the nonlinear examples. The results are proposed for independent review.

* **Each shell separately.** Fix any marked site. For infinitesimal motion of all sites out to any radius, if contacts do not shorten to first order then the sum of squared distances to the marked site cannot decrease to first order on **any** of the concentric shells. No first-order information outside this finite ball occurs. The proof resolves each radius vector onto contact lines that reflect in the perpendicular foot, then sums openings along the corresponding chains.
* **Strict positivity on all contacts.** For a strictly decreasing radial weight of the kind on page 2 there is a force representation with strictly positive coefficients comparable to the weight on all contacts. The missing directions are paid for by a four-cube, a binary sign code, a demicube and a cross polytope.
* **Actual motions and arbitrary vacancies.** Allow unbounded accumulated motion with a uniformly small change on each original contact vector after one common alignment. Any sites may be omitted and the remaining ones must form a packing. At **each** retained site both the positive weight $U_a$ and its autocorrelation $B_a$ sum to at most one. A tie requires the whole reference up to isometry. The bound has a quantitative remainder for missing sites and opening contacts. The size of the permitted change depends on the weight and is existential. The motion on omitted labels still has to exist, without any separation test there.
* **Scope.** The $B_a$ estimate on arbitrary packings, for any single positive parameter up through the threshold, would suffice to solve the unrestricted problem. It remains open beyond the stated hypotheses. The [four-block example](../corona/README.md) already violates the test with $U_a$ at an empty position.

## Review and reproducing checks

The geometric arguments on pages 1–7 do not require computation. They use the [two types of references and their rigidity](../../../../../solo16/modular.pdf) and the [product slices](../../../../../solo16/layers/layers.pdf). The analytic application uses the [signed cardinal function](../../cardinal.pdf), the [spectral law](../../prob/prob.pdf) and [positive smoothing](../mean.pdf). The full parameter range uses the derivative enclosure, with a separate noncomputational argument on page 8 for sufficiently small parameters.

Run in this directory with assertions enabled. Use Python 3.10+ and python-flint for the last two. The optional process count is for Linux. Omitting it uses one process.

```sh
python -ISB lines.py | diff -u lines.log -
python -B monotone.py --jobs 8
python -B monotone.py --strict --jobs 8
```

[Local identities](lines.py) include a representative extended Hamming code check. The argument for all codes uses the unique correcting bit. The two interval computations with [the same implementation](monotone.py) change precision, series cutoffs, inner and outer quadrature, integration cutoff, Chebyshev degree and angular resolution. Compare the [first](monotone.log) and [second](monotone_strict.log) logs. The last printed digits can vary. These calculations are supplementary to the mathematical proof and require review of its analytic error estimates.
