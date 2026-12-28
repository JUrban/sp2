# Three angular intervals and common near contacts

[Six-page proof](bands.pdf) · [LaTeX](bands.tex) · [Determinant calculation](check.py) · [Graph comparison](graph.py)

For arbitrary unit vectors in dimension 15, with mutual inner products in

$$[-1,-0.75]\ \cup\ [-0.355,-0.337]\ \cup\ [0.16,0.167],$$

the size is at most **77**. Theorem 2 gives a weighted inequality for any list of at least 78 unit vectors in this dimension, with no restriction on the inner products. Lemma 3 is a logarithmic determinant estimate for arbitrary symmetric integer matrices compared to a real symmetric matrix.

In a packing in dimension sixteen, fix two centers at squared distance from 6.42 through 6.46. Consider centers at squared distance at most 4.004 from both. If their mutual squared distances below 8.4 all belong to $[4,4.004]$ or $[6.42,6.46]$, there are at most **77** such centers. This assumption on the mutual distances is essential to the argument. Page 4 gives a count of the violations needed for larger sets.

**Why use an integer matrix?** On the same angles one can give distance labels on **93** vertices whose pair and triple counts satisfy the entire family of harmonic inequalities in Section 5, in every degree. The labels come from a single graph. All the indicated triangles exist separately. The whole configuration cannot exist. The comparison uses the [Bachoc–Vallentin approach](https://arxiv.org/abs/math/0608426) to spherical codes. It does not purport to apply to every enhancement of those tests.

The [earlier estimate](../../uniqueness/minor/README.md) for a different list of distances used arithmetic of distances with small denominators. In the present argument the integrality comes from rounding a test matrix for arbitrary real data.

## Reproduce

The proof prints the constants and all graph labels. The following use standard Python with assertions enabled.

~~~sh
python -ISB check.py | diff - check.log
python -ISB graph.py | diff - graph.log
~~~

The first program checks the projection, six endpoints, concavity and logarithm estimates by rational arithmetic. The second enumerates triples at one vertex of the transitive graph, checks the scaled matrices for degrees 1 through 9 and the common bound for all higher degrees. The analytic proofs still need outside review.
