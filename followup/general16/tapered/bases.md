# Locating the weighted common-neighbor excess

[Sampled calculation](bases.py) · [Output](bases.log) · [Both fits](profile.log) · [Normalization](../tier/triangle_profile.md) · [Mean and its consequences](../response/README.md)

After adding the three continuous counts, the weighted mean in the
numerical multipliers has risen to 545.73. Restricting to contact
pairs as bases and contact triangles alone gives 451.84. Here is a
breakdown of the full mean by the **longest squared side** of each
triangle. Each row includes payments at all three corners.

| Range | Previous fit | New fit |
|:---|---:|---:|
| 4 | 477.782 | 436.124 |
| Above 4 through 4.01 | 42.647 | 46.147 |
| 4.01 through 4.1 | 12.930 | 0.039 |
| 4.1 through 5 | 1.248 | 63.263 |
| Above 5 | 0.226 | 0.158 |

In particular the large increase comes from triangles with two short
legs and a longer base. Squared sides near $(4,4,4.71)$ account for
over 51 units in the last fit and those near $(4,4,4.19)$ for over
11. With an **oriented base** in $[4.68,4.8)$ the exact pair
constraints are sampled separately from the triangle constraints.
The multipliers here correspond to about 1010.5 bases and the
[discounted weight with cutoff .4](../angular/soft/wedge/joint/discount.md)
totals about 353793, or about **350.1 per base**. Compare the
proved upper bound 570. In the smaller interval $[4.002,4.01)$ the
fit has negligible pair mass and over 113000 units of that same weight.
That is an inconsistency easily detected by the edge inequality.
As in the previous fit, it may move between intervals on reoptimization.

These numbers concern a numerical solution to a sampled problem.
There is no realization claim. The first table uses the bins in
the linked script with ordinary floating point precision. Run
`python -IB profile.py` and `python -IB bases.py` here.
