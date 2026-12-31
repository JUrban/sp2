# Which rational lattices remain?

December 31 at 08:01 UTC. [The reduction to periodic packings](../README.md) still allows arbitrary denominators. Let $M$ be any full rational lattice containing all differences. For rational $t>0$ define
$$
   D_t=[M^*:M^*\cap tM],\qquad B_t=[tM:M^*\cap tM].
$$
Then $B_t t^{16}\operatorname{covol}(M)^2=D_t$. The matrix $e^{\pi i t|x-y|^2}$ indexed by the sites in a growing ball of volume $V$ should have operator norm at most
$$
        \frac{t^8 V}{\sqrt{D_t}} +o(V).
$$
Indeed, remove unit phases from rows and columns. The result is a submatrix of the Fourier matrix on a group of order $B_t$, with repetitions of at most $V/(B_t\operatorname{covol}(M))+o(V)$ per row. The same estimate with $D_t=1$ should hold even for arbitrary separated sets, by applying the continuous Fourier transform with two smoothed cutoffs.

Write $\theta=\pi |x-y|^2/2$. In the complementary bands $\cos(2\theta)-2\sin\theta\ge1$. Consequently
$$
    \rho\le D_1^{-1/2}+(128\sqrt{D_{1/2}})^{-1}.
$$
The quotient $D_1/D_{1/2}$ divides $2^{16}$ by comparing indices. Thus above the desired $1/16$, $D_1$ is at most 256 or one of 257, 258, 259, 260, 264, 272. This bound uses no assumption on minimal norm in $M$.

There is further information in the matrices. On a rational grid displacements in $K=M\cap M^*$ preserve squared lengths modulo two up to parity of $|k|^2$. Split by the kernel of this bit in $K$. Two groups at non-even distance can have only one residue modulo four between them, since the sign of the sine fixes the lift. The resulting rectangular constant blocks are severely size restricted at time $1/2$. Within each group the squared lengths are even. Investigate how much the separation assumption gives on top of the matrix bounds.
