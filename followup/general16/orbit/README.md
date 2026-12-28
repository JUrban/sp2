# Thirty shared contacts and exceptional distances

[Six-page proof](orbit.pdf) · [LaTeX source](orbit.tex) · [Related trace bound](../trace/criterion.md)

Fix a packing of separation one in dimension 16. About each center count the neighbors through squared distance 1.00004 as near contacts. For how many other centers at squared distance at least 1.99984 can there be 30 common near contacts? Write this number as $b$. There are at most 30 for each such pair of centers by the trace argument.

Suppose all squared distances among distinct near contacts are in these bands.

| Lower | Upper |
|---:|---:|
| 1 | 1.0008 |
| 1.5892 | 1.6108 |
| 1.9992 | 2.0018 |
| 2.1242 | 2.1258 |
| 2.3992 | 2.4008 |
| 2.4992 | 2.5008 |
| 2.8092 | 2.8408 |
| 3.0992 | 3.1208 |
| 3.6792 | 4.0008 |

Then **$b\le1$**, attained on the regular cross-polytope. More generally let $H$ count the unordered pairs of near contacts whose squared distance lies outside these bands. Then
\[
 b(b-1)\le8\,000\,000H,\qquad
 9b^2\le60\,000b+8\,000\,000H .
\]
These inequalities hold also for averages of $b,H$ over centers. They apply without any presumption of periodicity.

Every set of 30 gives fifteen pairs. For another near contact its distances to the two members of each pair have almost the same sum across all fifteen pairs. The sum of the squared differences is also constrained. A finite list of tests restricts the common sum so much that a second application to the axis of another family rules out disjoint families with all cross distances in the bands. The proof treats overlaps as well.

The bands come from concentrations in a numerical relaxation. They do not include every distance in the Barnes–Wall contact shell. The result is a local restriction. A global bound using it needs additional inequalities.

## Verification

Run the following here with standard Python 3. Assertions must be enabled.

~~~sh
set -eo pipefail
for k in outside cross limits
do
    python -B "$k.py" | diff -u "$k.log" -
done
~~~

[Interval sums](outside.py) · [Piecewise quadratic check](cross.py) · [Geometric constants](limits.py). The first two prove the same scalar lemma by different calculations. See the [proof](orbit.pdf) for the application of each check. This draft would benefit from independent review.
