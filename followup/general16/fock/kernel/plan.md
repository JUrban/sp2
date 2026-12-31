# Can a separated set support a dependence of coherent vectors?

December 31, 00:56 UTC. Revisit the atom at zero in the
[initial plan](../plan.md). For a hypothetical density excess one
can assume strict separation and periodicity with cubic periods.

1. For a finite union of lattice cosets with arbitrary independent
   displacements of small fixed radius, almost surely the closed
   span in the full coherent space is everything, or every vector
   lies outside the closed span of all the others. If the others have
   a proper span, hitting it with the next vector is a null event
   by holomorphicity. Use covariance, an elementary trace per cell
   identity and ergodicity to distinguish the cases and calculate the
   mean mass of the kernel projection. At the critical density,
   injectivity on square-summable coefficients does not imply
   minimality.
2. With no randomness one still has the lower bound on nullity.
   At a site of maximal diagonal of the kernel projection one gets
   an exact identity on all holomorphic polynomials, with coefficient
   one at the origin and all other coefficients of modulus at most
   one. This can be used at every slightly increased scale, and
   persists after lowering the scale with Gaussian decay.
3. Is the null relation a frequency test that local inequalities
   can exclude? First test radial positive kernels obtained by
   displacing higher number states. One potential obstacle is a
   formal correlation concentrated on contacts of total signed mass
   $-\exp(2\pi a)$, just enough to cancel the diagonal.
4. For cubic periods $L$ with $aL^2$ integral one can also use finite
   fibers. Generic periodic perturbations ought to give a genuine
   sampling inequality in the supercritical case, with enough slack
   to work simultaneously over all boundary characters. Determine
   whether this is useful beyond the nullity identity.
## A quantitative finite proof

00:58 UTC. The compactness and transport argument for the exact
limiting worst fraction of eigenvalues near zero can be made
elementary. Write $\lambda=a^d$, $\alpha=\min(1,\lambda/\rho)$.
Match at least $\alpha N$ sites to distinct cubes of volume
$1/\lambda$ at uniformly bounded distance. Fractional matching
comes from the assignments at density $\rho$, followed by bipartite
integrality. Pass to the matched principal submatrix.

At threshold $e^{-L}$ discard sites within $C\sqrt L$ of the faces
of a much larger cubic grid of side $L^{3/2}$, averaging the grid
translation. This costs $O(N/L)$ sites and makes the cross-block
operator norm $o(e^{-L})$. The assigned small cubes still work
separately on every retained block. Each block contains at most a
polynomial in $L$ sites. The mean log determinant estimate now
bounds the expected remaining fraction by $O(\log L/L)$ at fixed
movement radius. Interlacing restores the full matrix with an
additional $1-\alpha$. Almost optimal arrays in balls force the
reverse limiting fraction just by truncating the coherent expansion.

This removes any aspect ratio condition on the arrays and gives
a quantitative rate. The polar-decomposition trace argument is
still useful for passing from a spectral fraction to a genuine
infinite square-summable dependence.
## A local polynomial objective

01:01 UTC. For the site $y_i$, minimize
$$
 \sum_j |\mathbf 1_{j=i}-
      e^{-\pi a|y_j-y_i|^2/2}p(y_j-y_i)|^2
$$
over holomorphic polynomials of degree at most $k$. The limit is
$K_{ii}$ by centering, polynomial density and orthogonal projection,
where $K$ projects onto the kernel of the infinite Gram operator.
Use the finite estimate with blocks of side a small multiple of
$\sqrt{k}$. Discard unmatched labels at cost $\beta$ and a strip of
width $C\sqrt L$ at their boundaries for source coefficients. Use
only interior eigenvalues at least $e^{-L}$. Boundary and unmatched
labels are extra rows that can be annihilated at a dimension cost
of one per such row. Beware paying for unmatched labels twice.
Apply this construction to the whole block matrix first, then use
matching just for the rank estimate by interlacing. Coefficients
inside the block have norm at most $e^L$, tails outside negligible
and Taylor truncation to degree $k$ at the tested point inexpensive.
Optimize $L$ for a uniform convergence rate.
