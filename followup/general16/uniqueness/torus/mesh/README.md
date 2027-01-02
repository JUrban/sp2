# Finite witnesses for Euclidean moment bounds

[Five-page paper](mesh.pdf) · [LaTeX](mesh.tex) · [Original plan](plan.md) · [An example with 256 labels](../README.md)

**At any fixed order every strict excess in the Euclidean moment test has a finite rational periodic witness at that same order.** This includes the stronger four-point test with arbitrary quadratic squares. For the marked formulation the stationary supremum equals the Euclidean infimum of [Cohn, de Laat and Salmon, Definition 2.2](https://arxiv.org/abs/2206.15373), divided by unit ball volume. The passage to finite graphs also gives a convergence bound in the order towards the true packing density.

Use centers at separation two. In dimension sixteen take the cubic torus of side $2t$ on mesh $1/t$ for integer $t\ge2$. Let $a_t$ be its maximum mean count in the finite program and $b$ the Euclidean supremum in centers. Then

$$
 \frac{a_t}{(2t)^{16}}\le b\le
 \left(\frac{t+2}{t-1}\right)^{16}\frac{a_t}{(2t)^{16}} .
$$

This deals with the existence of finite witnesses. The size guarantee is weak. An error factor below 1.01 is guaranteed at $t=4824$, with over $10^{122}$ nominal sites. The [256-label example](../README.md) shows that small witnesses can exist on more convenient lattices of periods. That particular example cannot exclude the stronger four-point route. Whether any other example can do so remains open.

The proof is analytic. The main normalization check is on page three. The conversion from compact marked programs to continuous translation-invariant tests on page four follows Cohn, de Laat and Salmon's averaging argument, using whole cells instead of a cube. Independent review is needed.
