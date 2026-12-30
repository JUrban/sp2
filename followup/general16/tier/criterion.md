# Adding measured short-distance counts to the unrestricted criterion

[Universal inequality](../../solo16/universal/criterion.md) · [Local constraints](../flat/README.md) · [Individual spheres](../angular/soft/shell/proof.md) · [Mixed radii](../angular/soft/grouped/proof.md)

## Local change

Use the [flat criterion](../flat/README.md) at minimum distance two with $r=|x-y|^2/4$, $T=1.61$, $e=.025$ and neck $.016$. For distinct sites the following five functions $b$ have $\sum_{y\ne x} b(r)\le M$ at **every** $x$, with no lattice assumption.

* For $d=2,10,40$ take the indicator of $1\le r\le 1+d/4000$ with $M=7031,7161,7670$ respectively.
* For $j=1,2,3,4$ let $a_j=(16384/z_j)^2$ with $z=(16370,16357,16345,16335)$. Take values $1,.985,.971,.958$ in succession on $[1,a_1],(a_1,a_2],(a_2,a_3],(a_3,a_4]$. The fourth function keeps just the first three intervals, with $M=7220$. The fifth keeps all four with $M=7244$. Set the values to zero elsewhere.

Each bound follows directly from the indicated angular proof. Both proofs are for arbitrary configurations of neighbors. Take nonnegative prices $\nu_i$ for the five functions. Add
$$
      \sum_{i=1}^5 \nu_i\left(M_i-\sum_{y\ne x}b_i(r)\right)
$$
to the nonnegative expression centered at $x$. This increases the constant from $g/2$ to $g/2+\nu\cdot M$ and changes the diagonal from $D$ to $D-\nu\cdot b$. No change is made to any of the triangle or long-edge conditions. At an interior discontinuity the payment at the point uses the larger score. Checking both closures of the adjacent intervals with the corresponding values suffices. The purchase also works for finite configurations.

With the notation of the universal inequality and $\sigma=16$, the resulting upper density bound is
$$
     \frac{256}{8!Q(0)}
     \left(P(0)+\frac{g/2+\nu\cdot M}{65535}\right).
$$
In the data all five prices are the integers in `short_counts` divided by the unit of the original Gram matrices. The head $g$ is still the actual top entry of the first matrix in real units. The [first check](../../solo16/universal/ucore.py) adds indicator jumps using the right end of each subinterval. The [integer replay](../../solo16/universal/crosscheck.py) uses the constant value just after the left end. Each implementation applies the change only when the five prices are supplied.

## Radial change

After verifying all conditions for the original radial part, a replacement can use the [bounded support of the long-edge term](../radial/README.md). For the replacement we impose the **pointwise comparison** $P_{\rm new}(16r)\le P(16r)$ over the entire interval $1\le r\le4+2e$, including the portion containing the five scores. This directly preserves every diagonal inequality and every long-edge test. Beyond that interval the replacement must be nonpositive, since a positive share requires $r<4+2e$. The transform polynomial must have positive value at zero and be nonnegative throughout the positive ray. Now use the displayed quotient with both $P,Q$ replaced. The checks are by [rational subdivision](check.py) and [independent polynomial root isolation](cross.py).

For the finite statement use a second replacement with the same requirements and the spectral comparison from the [volume paper](../volume/volume.pdf). The price change was a sum of pointwise valid inequalities, so the bound for any finite set is retained. The Fourier multiplier is unchanged. For quotient $b$ of the second replacement the union of balls of radius $\sqrt3$ has volume at least $\pi^8/(8!b)$ per point. Apply this to all subsets to obtain disjoint allocations as in the volume paper.
