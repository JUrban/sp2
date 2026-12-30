# Tests of the complementary contact hypothesis

05:24 UTC. A direct spherical three-point grid relaxation allows 4320 with essentially no paired points and mean cap size close to eight. This only tests the method. The cap of a vector $u$ consists of $v$ with $u\cdot v\le -3$ among the other contacts of a given center. It has at most eight points, by squaring the sum and testing against $u$. At eight they must have all products with $u$ exactly $-3$, mutual products exactly $2$, and sum $-6u$.

For any other point $w$ in the star write $x=u\cdot w$ and $t_i=v_i\cdot w$. We have
\[
  \sum t_i=-6x,\qquad \sum t_i^2\le 8+4x^2.
\]
Indeed the projections of the $v_i$ have Gram matrix twice a projection with kernel the all-ones vector. In particular at $x=2$ if two of the $t_i$ are $-3$ or smaller then both are exactly $-3$ and all the others are $-1$. There is just one possible point, $w=-u-v_i-v_j$. The same point can occur as the opposite in the second layer around the cap. A strong packing constraint may need to count these forced occurrences. The first relaxation also leaves room for fewer than eight in each cap and interior values of many products. Two finer attempts to minimize the mean cap size directly returned solver failures.

A global line of thought is to use the gap modulo four at all distances. For point sets of positive upper density, averaging $e^{\pi i h|x-y|^2/2}$ in $y$ for a few integers $h$ forces at least one large coefficient for each $x$. Cauchy--Schwarz as in the uniform spectral paper makes many pair differences into strong ordinary frequencies. Be careful about expecting a rational grid. A cut and project set with a small internal window, with external and internal quadratic forms summing to an even multiple of two, would automatically have these residues and might be aperiodic. In that construction the exact contacts require equal internal coordinates, so the star bound could still hold. A grid with rational Gram matrix and very large period can reproduce finite counterexamples if its phase conditions and the minimum distance are compatible.
