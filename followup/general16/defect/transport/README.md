# Pairing errors modulo one

[Nine-page paper](transport.pdf) · [LaTeX source](transport.tex) · [Arithmetic checks](constants.py) · [Plan](plan.md) · [Proof idea](affine.md)

**A bound on arbitrary pairings.** Take two lists of the same length $n$ in dimension 16. In each list points are at least two apart, lie in a radius-$R$ ball and $n\ge R^{16}/1024$, with $R\ge1$. Measure the distance of each cross inner product to the nearest integer, allowing arbitrary offsets on the rows and columns. The **mean in any matching** of the whole lists is at most **1024 times the root mean square on all pairs**. Equivalently all entries can be covered at once by nonnegative costs on the rows and columns, with the same bound on the mean of the sums of costs.

The proof works at once for errors of arbitrarily many different sizes. There is no dependence on $R$ in the constant. Theorem 2 handles arbitrary joint distributions of finite support in all dimensions. The square of the constant grows at most logarithmically in the inverse density in fixed dimension. A sparse example on page 4 needs this order even for matchings with every pair at bounded distance, measured using half squared distances.

**A second proof for bounded vectors.** Theorem 3 uses integer minors, requires no density hypothesis, and gives a constant of 32 for products of vectors of norm at most two in dimension 16. Corollary 4 treats products of matched contacts, including those in triangles.

**Consequence for arbitrary packings.** Let $\delta$ be the root mean square distance of $(p-q)\cdot(r-s)$ to integers over four independent uniform centers in a window. Theorem 5 controls the entire Gram matrix after translation, with a price on each site of mean at most $2048\delta$. Corollary 6 bounds the density excess plus a stability term by $O(\delta)$ and a boundary term. This is a conditional route to the sharp bound. No hypothesis about the parity of the squared distances is needed, but we have no reason forcing $\delta$ to be small.

**An equivalence with a grid problem.** A denser packing might have a region of rare types on a large integral background. If $\delta$ is small even conditioned on any fixed center, Theorem 7 shows that every site fits near **one** reciprocal Barnes–Wall grid, provided the density in the ball is near or above target. The remaining grid question permits arbitrary occupancy on all 256 classes. Theorem 8 shows that the following are equivalent.

* The sharp bound holds on this full grid.
* The density estimate for general packings improves to $O(\delta^2)$ plus boundary error, omitting the stability term.
* It improves to any $o(\delta)$ plus boundary error as $\delta\to0$.

For necessity, embed a grid patch in a large Barnes–Wall reference. The mixed products are integral if at most one point comes from the patch. Density excess scales with its volume fraction, but the mean square costs only the square of that fraction. The equivalence leaves these assertions open.

### Review

Theorems 1–5 and Corollary 4 have analytic proofs independent of the earlier packing papers. The optional arithmetic script uses only the Python standard library.

```sh
python3 -ISB constants.py | diff -u constants.log -
```

Corollary 6 uses [the signed parity estimate](../color/color.pdf#page=10). Theorem 7 also uses [rounding a dense set](../linear/linear.pdf) after scaling by $\sqrt2$, and [the span of an equality example](../../sparsegrid/even/even.pdf#page=6). Their shared reference patterns are in [the modular paper](../../../solo16/modular.pdf).
