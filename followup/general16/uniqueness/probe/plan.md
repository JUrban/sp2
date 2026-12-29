# Testing local variance from arbitrary positions

December 29, 23:15 UTC. [The three-point obstruction](../cyclic/README.md) applies to a particular class of positive tests. Is it possible to use the same pair and triple statistics differently? The [positive smoothing](../../defect/cardinal/mean/README.md) suggests allocating volume fractionally using a nonnegative function. A preliminary step is to quantify the discrepancy between fields observed at a random point in space and at a random neighbor of a center. There is a test whose sign runs opposite to the kernel positivity at a center.

Suppose a nonnegative $h$ sums to at most one on every packing of minimum separation two. Take $h(x)=(1-|x|^2/2)_+$ by the Blichfeldt inequality. For any localized $g$, let $F=g*P-c$. Then
$$
      \sum_{p\in P}\int h(x-p)F(x)^2\,dx\le\int F^2.
$$
Use the torus version or take means. Only three-point data are required. The left side is an **upper** bound test on positive kernels centered at a point of the packing. It can also be interpreted as a variance test on the complement of the fractional allocation.

* The [seven-radius measure](../cyclic/data.txt) appears to require about 1.21 times the upper bound even with a Gaussian for $g$ and $c$ equal to the spatial mean. In polynomial multiples of a Gaussian the largest ratio observed is over 3.2.
* An independent approach simplifies the test by averaging inside each patch first, then by projecting onto seven counts and optimizing over all $g$ in frequency space. This gives a ratio about 1.496, easily detectable with a single linear combination of the seven counts. It should be possible to certify using polynomials or Bessel integrals on only a short frequency interval.
* Reoptimizing the 84 parameters in the inner triangle law repairs the radial tests with one choice of $h$. The sampled slack in the older PSD tests only fell from .01959 to .01610. Before drawing any further conclusions, test many choices of $h$, higher angular modes and marks. This is a question about a candidate mechanism and the unrestricted bound. It remains open whether any proof at three-point level with additional constraints like these could be sharp.
