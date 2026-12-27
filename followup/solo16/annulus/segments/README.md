# Contact segments in dimension sixteen

Read the [13-page paper](segments.pdf) and [TeX source](segments.tex). The candidate proof gives the sharp Barnes–Wall density bound under two tests for unit balls in 16 dimensions.

1. Squared distances of distinct centers below 10 are 4, 6 or 8.
2. Two distinct neighbors touching the same ball have squared distance 4, 6, 8, 10, 12 or 16 between their centers.

The theorem allows a sufficiently small positive tolerance, with the precise tests on page one. The second exact rule only adds a restriction when the two neighbors are more than $\sqrt{10}$ apart. Both apply to [paired contacts](../paired/paired.pdf) as a special case. The new rules allow opposite steps to be absent at every center. The [four-distance theorem](../twelve/twelve.pdf) uses a different hypothesis. The unrestricted problem remains open.

The [plan and corrections](plan.md) describe the path to this proof. A key point is the distinction between an actual contact, a paired line and a direction added only for averaging. In Section 3 an unpaired step at a neighbor accounts for a possible violation of a projected polynomial bound. In Section 4 the cost of an entire end of a contact segment is bounded by four spherical averages, three of them centered at the unoccupied position. The appendix is an additional estimate for a subset of the neighbors at squared distance eight. The density proof does not use it.

## Reproducing the arithmetic

From this directory use Python 3.12 without optimization.

~~~sh
python -B replay.py
python -B replay.py --earlier --tables --primary --search
~~~

The first run checks the extra calculations with the standard library. The second adds python-flint 0.9.0, compares printed tables and digests with pdftotext and invokes the [earlier replay](../paired/README.md) with the same flags. The searches are optional. Omit `--search` to avoid extra dependencies. The searches use temporary directories, SciPy, NumPy, mpmath, CVXPY, CLARABEL and SDPA multiprecision. One numerical search for the supplementary bound reports a solver accuracy warning. Its output is checked by exact polynomial signs and rational matrix arithmetic. Reproducing search coefficients can depend on platform and versions.

| Calculation | Primary | Other implementation |
|---|---|---|
| Second shell, three cap bounds and supplementary estimate | [local.py](local.py) | [local_cross.py](local_cross.py) |
| Projected signs, full contact set, mixed moments and energy budget | [charges.py](charges.py) | [charges_cross.py](charges_cross.py) |
| Two-site estimates for ends of progressions | [ends.py](ends.py) | [ends_cross.py](ends_cross.py) |

All inputs are supplied, including [caps](caps.json), [joint shell](joint.json) and [supplementary bound](third.json). The two implementation paths were created in the same research project. Both proofs and arithmetic need outside review.
