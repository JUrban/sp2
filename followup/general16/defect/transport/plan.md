# Can we charge all errors at once?

December 29, 06:38 UTC. The [ordered argument](../pivots/plan.md) handles an explicitly prescribed first deviation. For arbitrary packings a continuous estimate with no threshold is desirable.

## Couplings

Use the distance $D(x,y)$ of $x\cdot y$ from $\mathbb Z$ for two lists with norms bounded by $a,b$, $ab=L$. Given any pairing with repetitions, compare its mean error $W$ with the root mean square $\sigma$ over independently matched endpoints. Try to prove $W\le C\sqrt{d(1+\log L)}\,\sigma$ in all dimensions with absolute $C$. A single string $x_i=2^i$, $y_i=2^{-i-1}$ has squared ratio at least $3m/4$ at length $m$. Take $d$ orthogonal copies for necessity of both factors.

Draw pairs independently with bias proportional to the diagonal deviation. Sample size $m$ of order $d(1+\log L)$. Form the signed residual matrix and normalize by the square roots of deviations on the diagonal. Expected off-diagonal squared mass is $m(m-1)\sigma^2/W^2$. If this is small compared with $m$ the residual matrix has high rank by a trace estimate. On the other hand subtracting a rank $d$ matrix leaves integers. A nonzero integer minor needs determinant at least one, in conflict with small error on the other singular values.

## Packing application

The sides of local triangles form two lists of vectors bounded independently of the size of the packing. Their cross inner products are alternating sums of four half squared distances. Thus total nonintegrality seen by local triangles can be charged against the root mean square of *global* deviations with no loss depending on the window size. Test the constants, and try to treat the odd-parity obstruction for single edges. The general problem requires some constraint making the cost payable.
