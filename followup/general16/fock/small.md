# Arbitrarily small movement tests

07:47 UTC. In complex dimension $d$ the weighted exterior product can be recentered separately in every variable. Write $W(V)$ for the squared norm of the resulting entire map. It equals $\det G_a(X+V)\exp(\pi a\sum |V_i|^2)$. Its mean on a product of complex disks of radius $r$ is log convex in log radius by monomial expansion.

When $a^d$ bounds the true packing density there is an assignment supported within radius two. Proposition 5 applied to uniform movements in the product of disks of radius two gives an exponential lower bound on the determinant mean. Interpolate from radius four to radius two to get
\[
  \E\det G_a(X+V)\ge\exp(-C N(1+\log^+(1/r)))
\]
at all smaller radii. Thus we can prescribe arbitrarily small movements, even depending polynomially on cardinality. Above the target density, on large balls at nearly optimal density, every such movement will have loss of order $N^{1+1/d}$ by the minimum degree argument.

For a typical independent movement, estimate the expected **logarithm** by keeping one monomial of bounded total degree $O(N)$ with a large coefficient. Choose the corresponding homogeneous component of one scalar projection of the exterior product. Its logarithmic mean on a product of disks is bounded below using one-variable Jensen in each coordinate, with cost at most $O(N\log N)$ because extracting one exponent $b_j$ costs at most $b_j\log(\text{total degree})$. Use Cauchy's estimate in one common complex parameter, followed by the Poisson formula, to pass from that homogeneous part to the full entire map. The logarithmic loss is still negligible compared to $N^{1+1/d}$. This would give the same leading rate in probability and in mean over the movements at all polynomially shrinking scales.
