# Arbitrary subsets with a residue condition on odd squared distances

**[Later results](../../../../../../../repeated/odd/README.md)** determine the exact maximum at binary rank ten and above, and give a strict density gap at binary rank sixteen in dimension sixteen. The table below describes the earlier bound.

[Four-page paper](occupancy.pdf) · [LaTeX](occupancy.tex) · [Tests](finite.py) · [Output](finite.log) · [Initial plan](plan.md) · [First bound](basis.md) · [Better ordering](greedy.md) · [Construction](lower.md)

This argument works in **every dimension**. Translate one point to zero and let $M$ be the lattice spanned by the set. All squared distances are integers. Assume all the odd ones are three modulo four, all are one modulo four, or the choice is fixed for each pair of classes modulo $2M$. Put $2r$ equal to the binary rank of twice a basis Gram matrix.

* The fraction of occupied sites is at most $4^{-r}((3/2)^r+O(r))$, with explicit constants in Theorem 1. The proof uses the rank of the differences to odd neighbors and a greedy independent set. An explicit family achieves the same leading term including its constant. The argument does not require the sites to have a period.
* In dimension sixteen, Corollary 3 gives explicit determinant thresholds for the sharp upper density $\pi^8/(16\cdot8!)$ for unit balls. In particular this holds when the binary rank is at least 12 and the lattice $M$ contains no unit vector. That last implication uses only the [modular bound](../../../../../../../../solo16/modular.pdf) on the even lattice $\sqrt2 M$. At binary rank 16 the table leaves open only the case that $\sqrt2 M$ is unimodular.
* The theorem is about packings with a restriction on **all** odd pairs. Arbitrary integer squared distances are still open. In rank zero, all inner products are integral and the earlier [parity theorem](../../../../../../color/README.md) already suffices without these restrictions.

For the thresholds, the construction through rank sixteen and exhaustive small checks, run the following in this directory with the Python standard library.

~~~sh
python -ISB finite.py | diff -u finite.log -
~~~

The tests are supplementary. The main inequalities are proved without calculation on those finite subsets.
