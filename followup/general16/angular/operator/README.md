# Can an upper bound on the spectrum help with four-center tests?

**[The cubic frame inequality](frame.md)** · [Tests of the old arrays](test.log) · [Adjusted arrays](adjusted/) · [New scalar checks](adjusted.log) · [Both all-degree checks](adjusted/verification.log)

For a contact configuration about one site in dimension sixteen, write
$A$ for the sum of the orthogonal projections onto the contact lines
with multiplicity, $n$ for its trace and $B=A-(n/16)I$.
Its largest eigenvalue is below 776 by a ninth-degree polynomial.
It follows that
$$
 0\le \operatorname{tr}(AB^2)\le776\operatorname{tr}B^2.
$$
This adds a linear condition on the moments of at most four packing
centers, with the center of the contact configuration included.
It separates **every** array from the [previous obstruction](../../edge/README.md)
with exact arithmetic. The four ratios of the averaged traces in those
arrays all exceed 1000.

## How much changes on reoptimization?

The original all-degree obstruction largely survives. Use the same
relaxation with two extra tests on the averaged traces. Use the cubic
inequality above and the valid condition
$\langle n\operatorname{tr}B^2\rangle\le6999\langle\operatorname{tr}B^2\rangle$
from the [contact bound](../record/README.md). Then the following
statements hold about its feasible arrays. Here $X_4,X_6$ are
counts per site on the two shells of squared distances four and six.

| Input | Result in the augmented relaxation |
|:---|:---|
| [Contact](adjusted/newcontact.json) | $X_4>6443$ |
| [Second](adjusted/newsecond.json) | $X_4>6243$ and $X_6>61440$ |
| [Weighted](adjusted/newweighted.json) | $(41.599 X_4+X_6)/(41.599\cdot4320+61440)>1.348$ |
| [Balanced](adjusted/newbalanced.json) | Both counts exceed 1.08458 times the Barnes–Wall counts |

The coefficient of each linear expression is the same at every
center. Applied to a finite packing, the inequalities follow by
averaging over its sites, even when the contact counts differ.
The arrays above are rational and their feasibility is checked
exactly. They need not be realized by any packing.

## Reproduction

Run `bash run.sh` with Python and python-flint. This checks the
four old separations, the four new scalar tests, the comparisons in
the table, and the original positivity conditions at every degree
in mode 3 with both programs. The [first scalar test](test.py)
reduces the formulas to power sums. The [second](cross.py)
evaluates the ordered summands.

[Optional search](repair.py) with `bash recreate.sh` uses the
dependencies of the earlier [four-center experiment](../../edge/README.md).
The logs in the data directory are exploratory, including a solver
accuracy warning for the balanced objective. Neither implementation
of the checks uses a numerical optimizer.

[Matrix generalization](matrix/README.md) with a sampled comparison across harmonic degrees.
