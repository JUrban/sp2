# Paired contacts in dimension sixteen

Read the [twelve-page draft](paired.pdf) and [source](paired.tex). Its proposed sharp upper bound is the Barnes–Wall density for packings of unit balls under two hypotheses.

* Every squared distance between distinct centers below 10 is 4, 6 or 8.
* Every step of length two from a center has its opposite at the same center.

Theorem 1 allows a small positive, unspecified tolerance in both tests. It permits nonperiodic packings. The [four-distance theorem](../twelve/twelve.pdf) imposes a longer cutoff and dispenses with the opposite-step condition. Neither result settles the unrestricted density question.

The steps that use the hypotheses are recorded in [the plan](plan.md) and the paper. Pairing forces integral products between contacts, gives integral mixed products with the second shell and turns contacts into complete lines. Section 6 explains why a ball cut from the packing may lose pairing. Its estimate with exempt centers bounds the cost of the cut.

## Reproducing the arithmetic

Use Python 3.12 without optimization in this directory.

~~~sh
python -B replay.py
python -B replay.py --primary --tables --earlier --search
~~~

The first run uses standard-library integer and rational arithmetic. The second includes the python-flint 0.9.0 implementation, checks the printed hashes and earlier tables using pdftotext and runs the prerequisite [replay](../twelve/README.md). Omit the optional search flag to check supplied inputs without regenerating them. Search runs use a temporary directory, NumPy, SciPy, CVXPY, SDPA multiprecision, CLARABEL, mpmath and python-flint. Numerical searches can depend on the platform. Saved inputs suffice for verification.

| Test | Inputs | Primary | Other implementation |
|---|---|---|---|
| Product with the third shell | [marked.json](marked.json) | [marked.py](marked.py) | [marked_cross.py](marked_cross.py) |
| Two-shell inequality and third shell size | [joint.json](joint.json) and [count.json](count.json) | [joint.py](joint.py) | [joint_cross.py](joint_cross.py) |
| Comparison with the Fourier pair | [lines.json](lines.json) | [angular.py](angular.py) | [angular_cross.py](angular_cross.py) |
| Signed sum over each line | [lines.json](lines.json) | [lines.py](lines.py) | [lines_cross.py](lines_cross.py) |

The two implementations belong to this same research project. Independent review of the analytic proofs and arithmetic is needed.
## Revision on 27 December

The first draft wrongly removed height four when there was a mark. A step from a common contact to a partner need not be a step from the original center. The revised argument keeps height four in the projected matrices. Its product with every marked line must be zero, by applying the mixed product rule at the common contact. Section 2.3 bounds the third shell more sharply at 4318 contacts by counting incidences with the first shell. Both estimates have two checks. The density conclusion is unchanged, with the energy margin reduced to 0.49 per missing contact.
