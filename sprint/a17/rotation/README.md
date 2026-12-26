# A four-dimensional Hadamard block in dimension fourteen

**Theorem.** Use center separation $\sqrt2$. Take disjoint full layers
$$
 \{h_i\}\times(b_i+U_iD_{13})\subset\mathbb R\times\mathbb R^{13}
$$
with arbitrary shifts and heights, allowing repeated heights. Suppose the frames have nine common axes and the remaining four axes in any pair either agree up to signs and permutation or have relative matrix $H/2$ with $H$ a sign matrix satisfying $H^TH=4I$. Then every interval of length strictly less than $1/2$ has at most four occurrences. The sharp upper number density is **four**, or center density **$1/32$**.

As usual it suffices to have the stated frame property separately in each five-layer window of span below $1/2$, with a decomposition that may depend on the window. The theorem includes all pairs of frames whose relative matrices are half-integral and whose disagreement is confined to the same four-dimensional space. In fact a unit vector with half-integral coordinates in that space is either axial or has four components of absolute value $1/2$, and the two types cannot be orthogonal.

## Proof

Assume a forbidden five-layer window. Classify layers by their frame up to signs and permutation.

* If at least four agree, the [parallel result](../line14.md) excludes even one point of the remaining layer.
* If every class has size at most two, use the [complementary-lift estimate and four binary columns](mixed.md).
* Otherwise some class has size three. The [cost argument](block.md) reduces this to strict weighted inequalities on ten common columns. The [finite argument](finite.md) rules them out. This works also when the two remaining frames differ from each other.

This proves the local claim. In an interval of length $L$ the count is at most $8L+O(1)$. Each internal layer has covolume two and tile diameter bounded uniformly over its orientation. The [cube count](../../a01/README.md) gives upper number density four. The [common-frame construction](../../../geometry/unions.md) attains it. $\square$

## Verification

Run the following at the project root using NumPy and Python with assertions enabled.

    venv/bin/python sprint/a17/check_line14.py
    venv/bin/python sprint/a17/rotation/check_mixed.py
    venv/bin/python sprint/a17/rotation/check_block.py
    venv/bin/python sprint/a17/rotation/orbit.py

The first command verifies the underlying parallel theorem. The second checks the mixed scalar bounds used for the case of small frame classes. The third checks the weighted block inequalities for the three-layer frame case. The fourth checks the common-column scalar bounds and weighted cuts in that case. The certificate tables contain only integer data. The proof uses no floating-point optimization.
