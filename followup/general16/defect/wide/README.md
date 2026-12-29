# A linear estimate with the half-circle test

[Nine-page proof](wide.pdf) · [LaTeX source](wide.tex) · [Plan](plan.md)

## Result

Let $X$ be $n>0$ sites in a ball of radius $R\ge1$ in a unit ball packing in dimension sixteen. Count as exceptional the ordered pairs of squared distance in any interval
$$
      (4j+2+\epsilon,\ 4j+4-\epsilon),\qquad j=1,2,\ldots .
$$
Let $m$ be their number. There are absolute constants $\epsilon,\delta,C,\kappa>0$ such that
$$
 16n+\kappa\int_{B_R} b_X
     \le\operatorname{vol}(B_R)+C R^{15}+C m/n .
$$
Here $b_X$ measures local discrepancy from periodic equality patterns with even squared distances. One can instead use a constant times the number of sites with more than $\delta n$ exceptions each. If every site has few exceptions, the boundary term alone suffices. One may ignore all pairs at distances below $cR$ for a sufficiently small fixed $c>0$, changing the constants.

Theorem 2 gives the structure responsible for the estimate. Under the maximum degree condition and at density close to or above the target, a single rigid motion fits all sites within $1/R$ of the part of the reciprocal Barnes–Wall grid of even squared norm. Along an exhaustion the fit is exact. The constants are existential. The bound gives no reason why the fraction of failures has to be small for a general packing.

## Proof dependencies

1. [Removing exceptional squared distances](../../removal/removal.pdf) gives a square-root error under this test. Only qualitative convergence on sequences is used. Before the final deletion of small classes, its proof gives a partition with uniformly small row variation under the maximum degree hypothesis.
2. [The modular Fourier pair and the equality classification](../../../solo16/modular.pdf) imply a sign balance on the two ends of the interval. This is the input to the new comparison argument on pages 3–7. The key improvement is uniform control at a single arbitrarily chosen site. The ability to compare with a positive proportion of the sites upgrades errors on fixed affine relations to $o(1/R)$.
3. [The earlier linear bound](../linear/linear.pdf), Theorem 3, rounds a dense packing assuming near-even squared distances at almost all pairs at each site. This more restrictive test follows from the comparison step, for sequences with vanishing maximum failure fraction in the half-circle test.
4. [The even part of the reciprocal grid](../../sparsegrid/even/even.pdf) provides two results. The span of any rooted equality pattern contains a copy of Barnes–Wall. On the recovered grid the stability inequality holds with only a boundary error. The latter uses [the finite Fourier test](../../sparsegrid/torus.pdf) and the modular pair.

The proof uses no numerical solver or lattice optimality result. Each of the dependencies is also a research draft subject to independent review.
