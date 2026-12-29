# Twenty-one centers in dimension sixteen

[Proof (5 pages)](extra.pdf) · [LaTeX](extra.tex) · [Earlier proof](../cluster.pdf) · [Planning note](plan.md)

At minimum distance $\sqrt2$, the least sum of squared distances to the centroid is $21-11/21$. The unique minimizer up to isometry consists of five opposite pairs from the cross-polytope and one point on each remaining axis. Double the value for unit balls. Theorem 1 also controls every distance for small moment excess. This extends the [finite packing range](../README.md) by one. It leaves the general density problem open.

The proof uses the matching lemma on page 3 of the earlier proof, which uses Edmonds' theorem. We then bound the cost of a path made of up to two matching edges and one residual edge, and use that bound to correct a Schur complement test. In the case with a large residual edge the affine correction is nonnegative at the actual data. It need not be nonnegative at the test vertices.

**Verification.** Run from this directory. The first implementation needs only the Python standard library. The second uses python-flint (tested with 0.9.0).

```sh
python3 -ISB check.py > /tmp/extra-check.log
diff check.log /tmp/extra-check.log
python3 -B cross.py > /tmp/extra-cross.log
diff cross.log /tmp/extra-cross.log
```

The [integer checker](check.py) and [full rational calculation](cross.py) give the same four rational minima from 28,860 tests. Compare [their](check.log) [logs](cross.log). The first verifies positive leading principal minors, while the second checks the full determinant and trace ratio. Both are internal checks. The proof and code await independent review.
