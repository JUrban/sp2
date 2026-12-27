# Three short distances in dimension sixteen

Read the [eleven-page draft](wide.pdf) or its [TeX source](wide.tex). This extension of [A range of angles](../angles/README.md) removes the last restriction on distances at or above the square root of twelve.

For a packing of unit balls the candidate proof gives density at most $\pi^8/(16\cdot 8!)$ under two exact rules.

1. Squared distances of distinct centers below 10 are 4, 6 or 8.
2. If two balls touch a common ball, the squared distance between their centers is outside the open interval (10,12).

The precise positive tolerance is existential, with the form of both tests in Theorem 1. The hypotheses permit nonlattices, nonperiodic packings, contact progressions with endpoints and pairs of almost opposite contacts. The unrestricted problem is open.

## Idea

Mark a pair with the largest deviation beyond the five nonopposite integral contact products. Its sum, when short enough, has very few possible positive projections on the rest of the contact set. This forces a nonzero amount of the first six spherical moments. An upper bound for the same sum of squares already decreases with each unpaired contact. Together they control the cost of truncating the Fourier comparison. In the numerical search for the angular coefficients, put the costs at the ends of the progressions directly into the objective.

## Verification

Run the following with Python 3.12 without optimization.

~~~sh
python -B replay.py
python -B replay.py --earlier --tables --primary --search
~~~

The first run executes the standard-library checks. The second includes python-flint 0.9.0, compares the digest in the PDF via pdftotext and passes all flags to the [angle replay](../angles/README.md). Omit the optional search flag to avoid regenerating numerical inputs. See the [segment README](../segments/README.md) for search dependencies and its supplementary solver warning.

The new table is [lines.json](lines.json). For the line and Fourier comparisons the replay runs the paired paper's four programs with the new flag `--wide`, using this table and the smaller limit of 2200 on the constant ratio. [ends.py](ends.py) and [ends_cross.py](ends_cross.py) verify the endpoint estimates. [check.py](check.py) and [crosscheck.py](crosscheck.py) verify the remaining polynomial signs and final calculation in two ways. The log files give the expected outputs.

The arithmetic checks are internal to this research project. The analytic arguments and code need independent review.
