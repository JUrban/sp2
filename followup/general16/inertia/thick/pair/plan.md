# Can the same bands pass the full two-point test?

31 December, 03:32 UTC. The [fourth moment test](../wave.pdf)
rules out a packing with the indicated spectral bands at number
density .0945 or greater. Is it really using information beyond all
linear pair bounds? The finite comparison in [sample.log](../sample.log)
is promising. Aim for a simultaneous positive measure with positive
Fourier transform, the required gaps on **both** sides, and the band
masses in the theorem. Set $\rho=.09484$ below the current general
ceiling. This would give a genuine separation on a class of spectra.
It does not produce a packing.

Write $a=2,b=\sqrt{9.5}$. Choose radial shell measures $A,B$ away
from zero with positive weights. We specify $B$ through $b$ with the
required masses times $\rho$. Let $h,k$ be signed radial densities
of compact support in the balls of radii $a,b$ respectively. Try
$$
 \gamma=\delta_0+A+(\rho+h+\widehat B+\widehat k)\,dx,\qquad
 \widehat\gamma=\rho\delta_0+B+(1+k+\widehat A+\widehat h)\,d\xi .
$$
Choose $h,k$ to cancel the continuous parts in both balls. This is
a Fredholm system with the radial Fourier transform between two
balls in both off-diagonal entries. The numerical inverse norm exceeds
$10^{18}$. Using Gaussian quadrature, free shell weights outside the
balls, and orthogonalizing the constraints **including** the weights
gives plausible positive solutions. Recomputing the densities from
rounded double precision weights fails. Correct the weights by small
relative amounts to recover the desired low Jacobi projections in
high precision. The data in atoms.txt give promising sampled minima
for both exterior densities.

To check the solution, work in squared radius divided by the ball's
squared radius, with probability $8x^7 dx$ on $[0,1]$. Use the
orthonormal shifted Jacobi basis. Truncate the two compact operators
by the series for the spherical mean and bound residuals with the
inverse norm. For exterior positivity use a power series on compact
intervals about zero, retaining all cancellation with exact integer
polynomial subdivision. For the unbounded intervals use the bound
one for the integer Bessel function and an $L^2$ estimate for the
unknown densities. Need to check the full details, particularly the
normalizations.
