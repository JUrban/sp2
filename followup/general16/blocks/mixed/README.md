# Completing the four-block theorem

[Six cases and the combined statement](mixed.pdf) · [LaTeX](mixed.tex) · [The partition 1+3+5+7](oddblocks.pdf) · [LaTeX](oddblocks.tex) · [Earlier 27 cases](../symmetric/README.md)

**All 34 partitions into four blocks.** For unit balls in dimension sixteen, impose periods $2\mathbb Z^{16}$ and the following coordinate condition. After a common translation, the fractional part is constant on each of at most four prescribed blocks, taking values zero or one half. It may depend on the block and the center. There are at most 4096 centers per period cell. Equality forces all squared distances even. Lattice and nonlattice packings attain equality. This conclusion needs no optimality theorem for lattices. It still assumes both the period group and the coordinate condition.

## Why these seven cases differ

* In five cases, a three-point test bounds the mean number of nonintegral squared distances at size 4096. Such pairs would form a complete bipartite graph. Its minimum possible positive mean degree exceeds the bound, so two blocks can be merged, giving the [three-block theorem](../last/last.pdf).
* In 2+2+6+6 we bound the number of partners at **any** cost outside the even integers. Most words then have no such partners. Their labels span a totally singular space and 16 small pair tests cover all 140 lines and planes which could still allow odd distances.
* In 1+3+5+7 two lists of nonnegative integers force all but a small number of words into four sectors. Puncturing those sectors gives two binary codes. The uncovered positions in their Hamming bounds are too few to permit any remaining incompatible sectors.

## Verification

Run the following from this directory. Keep the adjacent **last** and **symmetric** directories in place. Use Python with assertions enabled, NumPy and python-flint. The main matrix test can use standard Python alone with `slow` after the certificate name. This is slower. The separate equality arguments and the summation of the inequalities are in the papers.

~~~sh
sha256sum -c INPUTS.sha256
python -ISB tilt.py
python -SB pairs26.py
python -B pairaudit.py
for k in 1348 1447 2248 2446 3445 2266
do
    python -B mixed.py "$k.json.xz"
    python -B independent.py "$k.json.xz"
done
~~~

The [main verifier](mixed.py) uses binomial counts, integer Gram matrices and two ceilings. The [second implementation](independent.py) keeps ordered tensors, applies alternating sums on both indices, uses actual letters and computes rational maxima. The last column gives the resulting upper bounds rounded upward. In the last row the mean counts all costs outside the even integers. In the first five it counts only nonintegral costs.

| Blocks | Input | Main log | Second log | Mean |
|---|---|---|---|---:|
| 1+3+4+8 | [Integers](1348.json.xz) | [Compressed](1348.log) | [Ordered](audit1348.log) | 1.206384372 |
| 1+4+4+7 | [Integers](1447.json.xz) | [Compressed](1447.log) | [Ordered](audit1447.log) | 1.135062412 |
| 2+2+4+8 | [Integers](2248.json.xz) | [Compressed](2248.log) | [Ordered](audit2248.log) | 1.315916855 |
| 2+4+4+6 | [Integers](2446.json.xz) | [Compressed](2446.log) | [Ordered](audit2446.log) | 1.106617645 |
| 3+4+4+5 | [Integers](3445.json.xz) | [Compressed](3445.log) | [Ordered](audit3445.log) | 1.084603196 |
| 2+2+6+6 | [Integers](2266.json.xz) | [Compressed](2266.log) | [Ordered](audit2266.log) | 0.004339409 |

The [two inequalities](tilt.py) and the [subspace checks](pairs26.py) have [separate](tilt.log) [logs](pairs26.log). A [second implementation](pairaudit.py) checks both by a different enumeration and Walsh transform, with [log](pairaudit.log). See the [discovery notes](search/README.md) for numerical code and parameters.
