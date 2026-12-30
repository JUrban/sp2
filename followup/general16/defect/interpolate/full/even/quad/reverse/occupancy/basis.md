# An exponential improvement when the differences generate

06:04 UTC. Now assume $M=\mathbb Z(P-P)$ (translate a center to zero). The projections of occupied labels span the whole symplectic quotient. Use $w_i=2^{-k_i}$ as in the plan. Then
\[
           \sum_i w_i\le (3/2)^r+2r+2.
\]

Order the vertices by increasing $k_i$. Call a vertex early if no earlier vertex is adjacent to it. The early set is independent. A later vertex with an earlier neighbor is already adjacent to a member of the greedy basis of earlier rows of the binary adjacency matrix. The matrix has rank at most $2r+2$ by its bilinear formula. Charge this later vertex to one earlier basis neighbor. Since the receiving vertex has at most $2^{k_i}$ neighbors, each of weight at most $2^{-k_i}$ if later, it receives total weight at most one.

For an arbitrary independent set translate one of its members to the origin and use its totally isotropic projection span $U$ of dimension $t\le r$. Its members all have bit zero and distinct projections. Choose $t$ witnesses in the occupied labels whose pairings with $U$ form a dual basis. For every $a$ in the independent set these witnesses still have independent projections after subtracting $a$, by isotropy. Thus the number of odd connections to the witnesses is at most $k_a$. Their incidence bits are an affine injection into $t$ bits, so the sum of weights is at most $(3/2)^t$. This proves the estimate.

First applications at $r=7,8$ are stronger than the original calculation. Test refinements for $r=6$, where the target at grid covolume $1/16$ in the single-bit case is 16. The crude basis bound gives about 25.4. Since the graph spans, each early vertex has a different witness pattern, and most later neighbors of small weight already have expensive connections to the early rows. Exploit that asymmetry.
