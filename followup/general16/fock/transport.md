# A determinant comparable to the cost of spreading out

07:30 UTC. Let $G_a(X)$ be the Gram matrix in [the plan](plan.md), with complex dimension $d$. For $\tau>0$ independently move each point by the centered complex Gaussian of density $(a/\tau)^d\exp(-\pi a|y|^2/\tau)$. Let $Z$ be the expected determinant. Define $W$ as the infimum of $\sum_i\int |x_i-y|^2\,d\mu_i(y)$ over probability measures with combined density at most $a^d$.

* An upper estimate on $Z$ uses one scalar potential $h\ge0$. On the span of the coherent vectors at the displaced centers restrict multiplication by $e^{-h}$. Jensen's inequality for each eigenvector gives determinant at least $\exp(-a^d\int h)$, since the total pointwise density of an orthonormal family is at most $a^d$. Use Hadamard on the modified Gram matrix and average. The diagonal integrals become Gaussian convolutions at scale $1+\tau$. Spend an $\epsilon$ fraction of the exponent on their masses and optimize $h$ in the transport dual to obtain
\[
 -\log Z\ge(1-\epsilon)\pi aW/(1+\tau)-dN\log(1/\epsilon).
\]
* For the other side, inject the points into a translate of $a^{-1/2}\mathbb Z^{2d}$. A random shift of the cubes followed by matching gives total squared cost at most $W+dN/(6a)$ in the infimum. At criticality this square product grid has a Gram determinant at least $\exp(-C dN)$ by gauging to a convolution, then using Jensen on its symbol. In the complex displacement variables the wedge of unnormalized coherent vectors is entire. The evaluation bound at the matching displacements in a Gaussian norm on those variables gives
\[
 -\log Z\le \pi aW/\tau + dN(C+\log(1+\tau)+\pi/(6\tau)).
\]
Thus for large transport costs per point and large fixed $\tau$ the two leading constants can be made arbitrarily close.
* At $d=8$, $a=1/\sqrt2$, general optimality is equivalent to $Z\ge\exp(-C_0 N)$ on every finite two-separated configuration at any one fixed positive $\tau$. Indeed if general optimality holds, every such finite set admits an injection into Barnes--Wall moving points less than two (otherwise a finite gain can be repeated periodically). Spread out over its cells. Conversely any density excess gives $W\gg R^2 N$ along a sequence. Even subquadratic growth of the loss per point would suffice.
* Another target is the exact leading asymptotic on balls of limiting maximal density, using bounded independent perturbations and convexity in log scale. The smallest total degree in the exterior power is explicit. Agreement with a nearby square grid after scaling to the limiting density should make the tangent inequality sharp. Need check the cost of the bounded movements.

The determinant of a single unperturbed configuration may be small from accidental complex subspaces. Pointwise holomorphic interpolation in dimension greater than one is a different question. See [Seip](https://arxiv.org/abs/math/9204238), [Gröchenig, Haimi, Ortega-Cerdà and Romero](https://arxiv.org/abs/1808.02703), [Luef and Wang](https://arxiv.org/abs/2107.04988). The calculations here aim to require no interpolation theorem.
