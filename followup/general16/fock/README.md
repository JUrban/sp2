# Can independent displacements measure the optimal density?

**[Six-page proof](displacements.pdf) · [LaTeX](displacements.tex)**

Take any $N$ points at mutual distances at least two in dimension sixteen.
Move each point independently by a Gaussian vector of variance **2 per
coordinate**. Use any fixed cubic grid of side $2^{1/4}$, so cube volume
is 16. Let $p$ be the probability that all points land in different cubes.

The following statements are equivalent.

* Unit ball density is at most $\pi^8/(16\cdot8!)$ for arbitrary packings.
* Always $p\ge e^{-2N}$.
* Always $p\ge e^{-CN}$ for some fixed finite constant $C$.

We have proved the equivalence. The uniform probability bound is **open**.
Even one finite violation of the second inequality would disprove general
optimality. The independent movements are just a test, with no separation
requirement after moving.

## Results in all dimensions

* Theorem 1 recovers the optimal number density from the largest loss
  $-(\log p)/N$ at large variance. If the true density exceeds the
  reciprocal cube volume then this supremum is infinite at every fixed
  positive variance.
* Theorem 3 replaces the probability by an expected Gram determinant
  for any localized unit vectors resolving the identity. Normalized
  Gaussian coherent vectors give another equivalent test in even real
  dimensions.
* Proposition 5 gives an entropy bound with a term for unfilled volume.
  Proposition 7 expresses the best such bound by maximizing a concave
  function of $N$ real variables. For cube probabilities it misses the
  true logarithmic cost by at most $N$ with laws averaged on the cubes.

The proofs are analytic. The main review points are the passage to the
limit of finite determinant polynomials on page three, the entropy signs
on pages three and four, and the two successive limits on page five.
The proof of Corollary 2 uses only an elementary construction for the
known lower bound. No claim about lattice optimality is needed.

## Worst finite cost for any fixed variance

**[Four-page proof](quantiles.pdf) · [LaTeX](quantiles.tex)**

* In any norm, one plan controls the entire displacement distribution
  needed to attain a prescribed maximum density. One finite packing gives
  the reverse bounds for all increasing convex costs simultaneously.
  The worst normalized cost in each power mean differs by at most two
  from an explicit expression using the density, uniformly in dimension.
* In Euclidean space Theorem 4 gives explicit finite bounds and the
  exact leading term at every fixed Gaussian variance. If there is a
  density excess in 16D then the largest $-\log p$ at size $N$ grows
  as a positive constant times $N^{9/8}$. Otherwise it is at most
  $2N$ at variance two. The theorem leaves the dichotomy open.
* Sections 2 and 3 use finite transportation duality, Brunn–Minkowski,
  compactness, and maximizing the number of points in a ball.
  The displacement theorem does not use any determinant argument.

## How much movement is needed for coherent vectors?

**[Seven-page proof](fock.pdf) · [LaTeX](fock.tex)**

* In even real dimensions Theorem 1 permits independent movements of
  size $1/N$ or even $N^{-100}$. A uniform $O(N\log N)$ bound on the
  mean negative logarithm of the Gram determinant is equivalent to the
  packing bound. In dimension sixteen take $a=1/\sqrt2$.
* For arrays filling out large balls, Theorems 2 and 3 give the exact
  leading loss. Bounded movements give the same leading term for the mean
  of the logarithm and the logarithm of the mean. Unbounded Gaussian
  movements give two distinct rates above the tested density. The last
  example on page six explains why one of the assertions needs additional
  local control.
* Proposition 6 improves the coefficient of squared transport cost in the
  entropy argument for Gaussian movements. It is optimal for general
  arrays, with coincident points as witnesses. Whether separation permits
  an improvement remains open.

## Research trail

[Initial question](plan.md) · [Transport comparison](transport.md) ·
[Capacity](capacity.md) · [Unfilled volume](entropy.md) ·
[Cubes](cubes.md) · [A proposed fixed-width formula](rate.md)

The earlier numerical thresholds in the notes are superseded by the paper.
## Recovering the density from one complex coordinate

[Six-page proof and guide](scale/README.md). A single triangular
matrix involving one coordinate and the full Gram matrix detects
the exact excess ratio in the optimal packing density. The short
coordinate of increasingly flat ellipsoids gives the sharp examples.
In sixteen dimensions it would suffice to bound the mean integral
of a squared commutator over any fixed short interval. This last
estimate is open.
## What if we measure spectral mass at zero?

[Six-page proof and guide](kernel/README.md). The worst fraction
of eigenvalues near zero recovers the optimal number density above
the tested threshold with a uniform quantitative error, regardless
of the shape of the finite sample. An infinite version gives exact
mean nullity after independent perturbations of a periodic packing.
A polynomial approximation test at one center at a time has an
explicit convergence rate.
## What restrictions link distinct marked sites?

[Balanced projections](projection/README.md) give simultaneous
identities at every site and every edge, with the density built
into a constant diagonal. The simplest linear use of the averaged
second moment and Fourier comparison gives only ordinary linear
programming. The unresolved issue is how to use the matrix
information across edges.
