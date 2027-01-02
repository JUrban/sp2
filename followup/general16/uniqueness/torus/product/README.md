# An average parity inequality from four points

[Six-page proof](even.pdf) · [LaTeX](even.tex) · [Spectral application](spectral/README.md) · [Original plan](plan.md)

For a plus-type binary quadratic space of size $L^2$, put $t=L/16$. Take any subset. If the **mean** number of points at singular difference per point is at most $t$, counting the point itself, the size is at most
$$
     \frac{7+\sqrt{145}}2\,t=9.520797\ldots\,t .
$$
No transitivity of the relation is needed. Theorem 1 gives a tradeoff and allows weights in $[0,1]$. It applies to arbitrary integral squared distances through an [embedding lemma](spectral/both.pdf#page=2). Theorem 2 is a version for formal fourth moments satisfying both marked linear and unmarked quadratic positivity.

Use minimum distance $\sqrt3$. Take either $J=E_8\oplus E_8$ or $J=D_{16}^+$. On $J/\sqrt2$ with periods $\sqrt2 J$, the exact maximum under the two fourth-order tests is $152.3327\ldots$ labels out of 65,536. Barnes–Wall would require $159.8195\ldots$ in those units. For actual sets 144 fit and at most 152 fit. Attainment of 152 is open here. Each graph contains a lift of the [256-label example](../README.md).

### How it works

The same two tests that gave the exact [finite separation](../holes.pdf) also work in higher ranks. One projects the pair counts to a negative Walsh eigenspace. The other compares a frequency with the pair displacement. Their diagonal terms add to a count of parallelograms with a specific parity condition. Removing the fourth vertex, then applying Cauchy with two vertices fixed, leaves an inequality in just the size and even-pair count. For the proof with formal moments, deletion in (2.4) uses a difference of two counts. Individual tuple monotonicity at four points is not assumed.

### Checks and discovery

Use Python with SymPy and assertions enabled. [check.py](check.py) verifies the polynomial identities and constants in both papers and tests the Fourier formulas on sixteen exact small examples. Compare with [check.log](check.log). These checks do not replace mathematical review.

The [optional calculation](sdp.py), [symmetry reduction](spaces.py) and [output](search.log) concern the two-copy graph. With NumPy, CVXPY and Clarabel, run `python3 -B sdp.py` to test both kinds of squares or add `--squares` for just unmarked squares. This diagnostic treats 72 moment types using translation characters. It normalizes the single-site variable to one and optimizes the ratio of the second population moment to the first. Its near agreement with sixteen times the smaller calculation suggested searching for one argument across different dimensions. Both runs issued accuracy warnings. No numerical solution or symmetry reduction is used in the proof. The result proved here at order four uses both types of squares.
