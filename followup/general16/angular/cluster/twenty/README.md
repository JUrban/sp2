# Twenty centers in dimension sixteen

[Proof (6 pages)](twenty.pdf) · [LaTeX](twenty.tex) · [Planning note](plan.md)

For $4\le d\le16$, $m=d+4$ and minimum distance $\sqrt2$, the least sum of squared distances to the centroid is $m-(d-4)/m$. Exactly four opposite pairs and one point on every remaining axis of a regular cross-polytope attain it, up to isometry. The stability statement controls the distance errors if the total excess is small. Twenty unit balls in dimension sixteen give a minimum of $194/5$.

**Dependencies.** Use the [theorem for $d+3$ points](../../stress/three.pdf) after deleting one point. Use the [projection lemma](../cluster.pdf) from page 3 to find the matching. That lemma uses Edmonds' matching polytope theorem. The remaining proof is given here, including why the checks extend to smaller dimensions.

**Reproduction.** Run from this directory. The first calculation uses only the Python standard library. The second uses pplpy and python-flint (tested with 0.8.10 and 0.9.0 respectively).

```sh
python3 -ISB check.py > /tmp/twenty-check.log
diff check.log /tmp/twenty-check.log
python3 -B cross.py > /tmp/twenty-cross.log
diff cross.log /tmp/twenty-cross.log
```

The [integer calculation](check.py) and [full rational calculation](cross.py) give the same five rational minima from 26,267 tests. Compare [check.log](check.log) and [cross.log](cross.log). The first checks leading principal minors. The second uses the full determinant and trace ratio. Both are internal checks. The analytic steps and the implementations await independent review. This is a finite packing result. It leaves the optimal density of infinite packings open.
