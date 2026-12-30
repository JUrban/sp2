# Exact leading rate in a large ball

07:32 UTC. Take balls of radii tending to infinity on which a fixed separated set realizes its upper uniform density $\rho>0$. Translate to zero. Write $N$ for the count, $S$ for the sum of squared norms, $b=\rho^{1/d}$ and $L$ for the least total degree of $N$ distinct monomials in $d$ complex variables. The uniform upper density condition gives distribution throughout the balls and
\[
           L\sim d(d!\,N)^{1/d} N/(d+1)\sim\pi b S .
\]
For a displaced array $Y$, Cauchy--Binet shows $e^{\pi a S_Y}\det G_a(Y)$ is a power series with nonnegative terms starting at degree at least $L$. Comparing with the scale $L/(\pi S_Y)$ when this exceeds $a$ gives
\[
      \log\det G_a(Y)\le-LI(\sqrt{\pi a S_Y/L}),
\quad I(v)= v^2-1-\log(v^2)\text{ for }0<v<1,\quad I(v)=0\text{ above}.
\]
The reverse bound at leading order should follow from log convexity. At each $c>b$ the points can be injected by bounded displacements to the product square grid of density $c^d$. Use its determinant lower bound at $c$ and the bound one at $c'>c$ for a lower tangent at $a<c$. Let $c'\downarrow c$ and $c\downarrow b$.

* For Gaussian displacements the rate of $-\log Z/L$ is the infimum of $I(v)+(u-v)^2/\tau$ with $u=\sqrt{a/b}$. In the preceding upper estimate spend a small part of the displacement exponent on integrability as in the transport proof. For the lower estimate first rescale the points by $v/u$ then perform the bounded matching. Use the evaluation inequality of the transport proof.
* For displacements uniform in any fixed product of small disks the rate is $I(u)$ itself. No macroscopic shift is allowed. To get the lower estimate at $c>b$ apply the three-circles principle to the mean squared norm of the holomorphic wedge over scaled products of disks. On a bounded larger product, a good point is supplied by the grid. The upper growth about the original points is at most exponential in $N$ after centering each coherent vector by a separate magnetic translation. Convexity in log scale now gives the result.
* If $\rho$ is replaced by the universal maximal density, use finite separated arrays of asymptotically maximal size in balls. The uniform small-cube bound is automatic by adding two to the side and repeating. In dimension sixteen the [transport estimate](transport.md) at $a=1/\sqrt2$ and $\tau=2$ should give $Z\ge e^{-17N}$ under the sole assumption of optimality. Use the matching to every translate of Barnes--Wall and average over translates to get $W\le4N$. Thus a finite violation of this numerical inequality would disprove optimality.
