# Mean exception counts in dimension sixteen

Read the [nine-page supplement](average.pdf) and [TeX source](average.tex). It extends the [maximum-degree result](../defects/README.md).

For unit balls require squared center distances below 10 to be 4, 6 or 8. At any center count the contacts and form a graph on them by joining pairs at squared distance strictly between 10 and 12. All edges lie among contacts without an opposite. A sufficient condition for the sharp density bound $\pi^8/(16\cdot8!)$ is that the mean degree among the contacts without an opposite be at most 32 at each center with more than 3320 contacts. The condition holds automatically for an empty graph. A stronger version of the result permits the following mean degrees.

| Number of contacts at this center | Allowed mean degree |
|---|---|
| Up to 3320 | Any |
| From 3321 to 4010 | At most $32+5(4010-n)/4$ among all $n$ contacts |
| Above 4010 | At most 32 among the contacts without an opposite |

Theorem 1 specifies how to allow a sufficiently small positive tolerance, with the size existential. Barnes–Wall attains equality. No periodicity or lattice hypothesis is needed. General sphere packing in dimension sixteen remains open.

## Verification

Run the following using Python 3.12 without optimization.

~~~sh
python -B replay.py
python -B replay.py --earlier --tables --primary --search
~~~

The first run executes the new standard-library checks. The second runs the earlier checks, compares the digest in the PDF via pdftotext, executes the python-flint 0.9.0 verifiers and repeats the optional numerical searches. Omit the search flag to avoid regenerating numerical inputs. See the [segment README](../segments/README.md) for search dependencies and its supplementary solver warning.

| Calculation | Primary | Other implementation | Generate numerical input |
|---|---|---|---|
| Projection onto the plane of a marked pair | [projections.py](projections.py) | [projections_cross.py](projections_cross.py) | [find_projections.py](find_projections.py) |
| Ends of progressions | [ends_primary.py](ends_primary.py) | [ends_crosscheck.py](ends_crosscheck.py) | [find_caps.py](find_caps.py) |
| Second shell, degree and energy bounds | [account.py](account.py) | [account_cross.py](account_cross.py) | [find_joint.py](find_joint.py) |

All inputs are supplied. The search scripts write JSON files in the current directory. The replay uses a temporary folder. Both implementations are internal checks. The mathematical arguments and code need independent review.
