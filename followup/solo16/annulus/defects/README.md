# Exceptional angles in dimension sixteen

Read the [nine-page supplement](defects.pdf) or its [TeX source](defects.tex). It extends the [three-distance proof](../wide/README.md).

The candidate result gives density at most $\pi^8/(16\cdot8!)$ for unit balls under two exact rules.

1. Squared distances of distinct centers below 10 are 4, 6 or 8.
2. At any center take the contacts. For each of these, at most 32 of the others are at squared distance strictly between 10 and 12 from it.

Theorem 1 specifies how to allow small positive perturbations. The size of this tolerance is existential. The bound is attained by Barnes–Wall. No periodicity or lattice hypothesis is needed. The unrestricted problem is open.

## Method

The set of exceptions forms a graph on the contacts without opposites. Its degree controls both the cost of each contact and the number of nonintegral positive heights over a pair of nearly opposite contacts. For the third shell a projection into a hemisphere reduces one count from 2300 to below 1930. For the second shell six polynomial comparisons give upper estimates that can be used at the same time.

## Verification

Run the following with Python 3.12 without optimization.

~~~sh
python -B replay.py
python -B replay.py --earlier --tables --primary --search
~~~

The first run executes the new standard-library check. The second runs the earlier checks, checks the digest in the PDF via pdftotext, executes the python-flint 0.9.0 verifier and repeats the optional numerical searches. Omit the search flag to avoid regenerating numerical inputs. See the [segment README](../segments/README.md) for search dependencies and its supplementary solver warning.

[check.py](check.py) and [crosscheck.py](crosscheck.py) verify the five new tables, the additional uses of the segment table, the height tests, two projections and the final budget in two ways. The log files give the expected outputs. [find_joint.py](find_joint.py) generates the five new data files, and writes them in the current directory. The replay uses a temporary folder for this step.

The arithmetic checks are internal to this research project. The analytic arguments and code need independent review.
