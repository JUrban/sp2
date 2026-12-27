# A range of angles in dimension sixteen

Read the [nine-page draft](angles.pdf) or its [TeX source](angles.tex). This extension of [Contact segments](../segments/README.md) permits a whole interval of distances between two centers touching a third.

For unit balls in sixteen dimensions, the proposed proof of the Barnes–Wall density bound uses two exact rules.

1. Squared distances of distinct centers below 10 are 4, 6 or 8.
2. Centers touching the same ball, at squared distance above 10 from one another, have squared distance between 12 and 14 inclusive, or exactly 16.

Theorem 1 permits a sufficiently small positive tolerance, with the precise angular test on page one. The hypotheses permit nonlattices, nonperiodic packings, contact lines with endpoints and pairs of contacts which cannot both be extended to opposite steps at a single center. The unrestricted problem is open.

The proof bounds products on the interval by separating even and odd harmonic features. For a third-shell partner with $h$ common contacts having their opposites present at the first center, a direction perpendicular to them with nonintegral product against the partner has to lie in dimension at most $16-h$. A weighted variance controls the small values of $h$. This replaces the earlier projected semidefinite bound. Splitting the signed contributions between the ends of a progression permits angular averaging on the actual contacts alone.

## Verification

Run the following with Python 3.12 without optimization.

~~~sh
python -B replay.py
python -B replay.py --earlier --tables --primary --search
~~~

The first run executes [the standard-library check](crosscheck.py). The second adds [the python-flint 0.9.0 implementation](check.py) and passes the flags to the [segment replay](../segments/README.md). Omit the optional search flag to avoid regenerating numerical inputs. See the preceding paper's README for search dependencies and its supplementary solver warning. This extension has no new numerical data files. The paired paper's two angular verifiers now assert the upper bound 2800 for a constant-term ratio. The earlier saved outputs already gave smaller values.

There are 4,085,615 positive-deficit comparisons after the restrictions of Section 2. The arithmetic implementations both pass. These are checks within one research project. Outside mathematical review is needed.
