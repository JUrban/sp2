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

## Research trail

[Initial question](plan.md) · [Transport comparison](transport.md) ·
[Capacity](capacity.md) · [Unfilled volume](entropy.md) ·
[Cubes](cubes.md) · [A proposed fixed-width formula](rate.md)

The earlier numerical thresholds in the notes are superseded by the paper.
