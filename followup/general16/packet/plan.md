# Can oscillations at long range force geometric constraints?

The paper [A Strict Asymptotic Upper Bound for Unrestricted Sphere Packing](https://hexagonmath.org/pdf/2612.05232v1) uses wave packets and weighted Gaussian sums to control complex theta values without the lattice hypothesis. I read the analytic packet argument in Section 2. Its asymptotic conclusion gives no numerical bound in dimension 16. Here the possible application is different.

## Numerical observation

In the radial reoptimization with local parameters frozen at [the unrestricted bound](../flat/README.md), consider the nonnegative multipliers of the inequalities in the spatial variable. Convert to squared distances at separation two and restore the Gaussian factors. For damping $a$ near $0.1$, the weighted mean of $\exp(-\pi i b r^2)$ with weights $\exp(-\pi a r^2)$ has modulus about $0.95$ for $b$ near $0.742$ and argument near $\pi$. The ordinary two-point problem shows an even stronger peak. The dual variables of a restricted numerical fit do not give a feasible point for all the local tests. In particular tiny masses at some short radii may not be represented at all. The tail of the numerical quadrature is unreliable.

## Proposed test

Take two oriented contact edges $x,x+u$ and $y,y+v$ with $|u|=|v|=2$. Let $r_{ij}=|x+iu-y-jv|^2$. The alternating sum $r_{01}+r_{10}-r_{00}-r_{11}$ equals $2u\cdot v$. If every one of the four squared distances times $b$ is nearly odd, the scalar $b u\cdot v$ must be close to an integer. Large contact sets cannot have this property for most pairs of directions, by angular moment estimates. These four-point constraints are available at all cross distances.

* First test the angular estimate and the cost of the other three edges if one is marked. Estimate the strength after reoptimizing the radial measure. There is substantial freedom to change the tail, so separation of one approximate extremum alone is insufficient.
* Another test uses a single transition $r\to r'$ induced by moving along one contact edge in a pair of centers. The distribution of its projection is constrained by the first moments of the contact configuration. Summing over the other centers with Gaussian weights measures the width of the angular distributions left by the oscillation.
* The direct operator estimate used for the asymptotic proof has a simple refinement. When two translated copies of a set are paired with a positive definite Gaussian kernel, Cauchy--Schwarz in the kernel bounds the bilinear form by its norm on the unshifted set. This avoids replacing it by a bound for the sum about an arbitrary point. Test the constants before seeking a certificate.
