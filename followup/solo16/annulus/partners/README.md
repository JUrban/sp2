# Nearly opposite partners in dimension sixteen

Read the [eight-page draft](partners.pdf) or its [TeX source](partners.tex). This is a research proof for a restricted class of packings. It is awaiting outside review. The unrestricted packing and kissing number problems remain open.

## Statements

For unit balls suppose that squared distances between distinct centers **below 11.86** lie in $\{4,6,8,10\}$. The density is at most $\pi^8/(16\cdot8!)$, attained by Barnes–Wall. No restriction is needed at or above 11.86.

The full theorem only requires the restriction below 10, together with a test at any center having more than 3900 neighbors touching it. At each such center one can forbid squared distances in $(10,11.86)$ between two of those neighbors, or use the [weighted count](../weighted/README.md). Theorem 3 allows a sufficiently small positive tolerance, with the size existential.

Theorem 2 is a local statement. At most 4320 points on the sphere of radius two in $\mathbb R^{16}$ can have all distinct-point inner products in $[-4,-1.93]\cup\{-1,0,1,2\}$. At equality the configuration is an antipodal integral spherical 7-design. If there are 4319 points, exactly one lacks its opposite.

## Why the estimate improves

At a fixed contact $v$, consider other contacts $w$ with $t=-v\cdot w>\sqrt8$, omitting the opposite. Cauchy–Schwarz bounds the sum of $t^2-8$ by eight. After adding carefully chosen spherical polynomials, two relevant costs become convex increasing functions of that same variable. Their positive parts vanish at zero. Thus both sums are bounded by concentrating the available eight into as few terms as possible. Two marked directions give a separate cost for the largest $t$.

This replaces the [incomplete line argument](../marked/README.md) in full. Nothing from that folder is needed for the proof or its replay.

## Verification

Run the following from this folder, using Python 3.12 with assertions enabled.

~~~sh
python -B replay.py
python -B replay.py --primary --tables --earlier --search
~~~

The first run uses only the Python standard library. The second includes all the earlier checks and a second implementation using python-flint 0.9.0. It compares the PDF digest via pdftotext and repeats the optional numerical searches. For the searches see the [dependencies](../segments/README.md). Some earlier searches give accuracy warnings. The proof uses the checked integer data and exact polynomial signs.

| Calculation | Primary | Other implementation | Generate numerical input |
|---|---|---|---|
| Two marked directions | [heights.py](heights.py) | [heights_cross.py](heights_cross.py) | [find_projections.py](find_projections.py) |
| Convexity, two shells and final comparison | [estimate.py](estimate.py) | [estimate_cross.py](estimate_cross.py) | [find_combined.py](find_combined.py) |

The two implementations are internal checks. They use separate algorithms for the spherical integrals, polynomial signs, linear equations and final integer ranges. Both find 4918 endpoints. The largest upper estimate per missing contact is below 40.05, compared with an allowed 41.0988 or more.
