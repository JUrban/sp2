# Cross counts on arbitrary translates

January 1, 00:03 UTC. The [fourteen-projection paper](../rank/mixed/all/README.md) restricts a Fourier table to the conflict set of one label. There is also a direct count on any two translates of one even lattice L. It does not need the binary rank to be high. Write $\Delta$ for the Gram determinant, $r$ for the radical dimension of $L/2L$, and $w$ for the difference of offsets. Let $X=w+A,Y=B$ with $A,B\subseteq L$. Assume $\sin(\pi Q(w+u-v))$ has one weak sign on all $A\times B$.

Normalize pair counts by $(256/\mathrm{vol})^2$ along growing balls (independent balls on each side also work with the product normalization). Count only pairs with $Q(w+u-v)$ nonintegral. Conjectured bound
$$
          2^r/\Delta\le 1
$$
and half this for $w$ of even or infinite order modulo $L^*$.

For $k$ the finite order of $w\bmod L^*$ split A by $t=w\cdot u\bmod1$. For each t the incompatible subset $B_t$ removes one possible layer $w\cdot v\equiv t+Q(w)$ if it exists. In particular every cross pair with $B_t$ has noninteger Q. Let $V$ be the affine difference span of $B_t$ modulo $2L$, of dimension d. All differences in the given part of A are orthogonal to V, by the mixed difference of the four Q values. Thus its parities are in an affine space of size at most $2^{16+r-d}$.

At odd k each t occurs equally on each parity and the product after summing is at most the claimed bound. At even k a t occurs on only half the parities at twice the rate. But on each possible parity there are two equally frequent lifts of $w\cdot u\bmod2$ and the common sine sign chooses at most one by testing just one $v\in B_t$. This cancels the factor two. Also on the B side, for each parity and each possible $w\cdot v\bmod1$ within $B_t$ use one site of A to force the lift. The density bound for $B_t$ gains an additional factor one half.

At irrational order fix a finite set of representatives of a spanning family in the affine image of B modulo $2L$. Equidistribution of $w\cdot u\bmod2$ in each parity of L holds uniformly. Except for finitely many endpoints, at each real t, the allowed parities of u in A lie on an affine space orthogonal to the span of the tests. This uses the same mixed difference applied to possible parity and lift values at t, even if a point with exactly that phase never occurs. One lift in two is available on A. The estimate holds for the whole mass product by equidistribution. In the finite case when the shift has no compatible layer, the whole mass product is controlled as well.

Test for sharper constants and extensions to different lattices. For arbitrary families of translates the main problem is to avoid paying once per pair of ambient translates.
## Irrational shifts give a much smaller constant

Both sides have the one-bit loss for an infinite-order character, so the first proof gives 1/4 instead of 1/2. There is a second gain. On each parity p in A and q in B take the closed support in the circle of length two of $w\cdot u + Q(w)$ and $w\cdot v$ respectively. For each fixed pair of parities subtract the two supports. The result lies in a fixed closed semicircle by the common sign. Consequently their projected supports modulo one have intersection of measure zero. A point common to two lifts requires an endpoint of the allowed semicircle. At such a point fixing the other lift restricts the first to one side locally, so the intersection cannot have positive measure. This works over the finite unions of parities. Write $a,b$ for the measures of the two projected unions in the circle of length one. Thus $a+b\le1$.

Let $d_B$ be the affine binary dimension on B. In the bound per parity and phase on A the measure a replaces the full one. In the trivial bound for B the measure b replaces the full one as each projected phase uses only one lift modulo two for each parity away from endpoints against a fixed test. The product in mass units is at most $(2^r/\Delta)ab/4\le 2^r/(16\Delta)$. Equality in the estimate should occur for complementary orthogonal parities and arc length half on each side.
