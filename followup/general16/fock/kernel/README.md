# How much spectral mass can accumulate at zero?

**[Six-page proof](kernel.pdf) · [LaTeX](kernel.tex)**

Let $\rho$ denote the unknown optimal **number density** of sites at
separation two. In dimension sixteen put
$\beta=(1-1/(16\rho))_+$. General optimality of Barnes–Wall is
equivalent to $\beta=0$. We prove three exact descriptions of
$\beta$. None gives the required zero by itself.

* **Small eigenvalues.** Move every point independently and uniformly
  in a ball of any fixed radius up to two, then form the coherent
  Gram matrix at scale $1/\sqrt 2$. At threshold $e^{-L}$ the
  supremum over all finite packings of the expected fraction of
  eigenvalues below or at threshold lies between $\beta$ and
  $\beta+O(\log L/L)$. There is no condition on the sample shape.
* **Infinite dependences.** On a periodic input of number density
  $\delta$, independent movements give exactly
  $(1-1/(16\delta))_+$ for the expected diagonal of the projection
  onto the square-summable dependences, averaged over one period.
  This proof uses only a trace per cell and the fact that nonzero
  holomorphic functions vanish on a null set. Injectivity at the
  critical density makes no assertion about deleting points.
* **Polynomial fit.** At each moved site, approximate the indicator
  of that site on the moved list by a holomorphic polynomial times
  a Gaussian centered there. Formula (5.1) specifies the error.
  The supremal expected mean squared error at degree $k$ lies
  between $\beta$ and $\beta+O((\log k/k)^{1/3})$. The same
  supremum works for finite and periodic inputs, at every degree.

Proposition 7 gives a necessary condition on one site of a periodic
counterexample even **without** movements. After centering the list
at that site there is an exact signed cancellation of every
holomorphic monomial with Gaussian weights. The coefficient at
the center is one and no other coefficient has larger modulus.
The phase is part of the unknown. A single such cancellation
elsewhere need not imply high ambient density.

## Review

* Pages 1–3 specify the hypotheses on movements. The finite upper
  proof uses two earlier proofs, [the assignment and entropy
  inequalities](../displacements.pdf) and [the bounded movement
  lemma](../fock.pdf). Use the matching just once and keep the
  assigned cubes after cutting into blocks.
* Page 4 derives the independent infinite statement. All motions
  are independent, even between periods. The infinite family
  after the movements need not itself be periodic.
* Pages 5–6 pass from the spectral bound to polynomials. Interior
  sites supply the columns. Use the rows of **the entire block**
  to form the projection, so there is only one dimension loss
  at the boundary. Center at the tested point before truncating
  degrees and retain the phases in the conjugation.

[Research plan](plan.md) · [One-coordinate test](../scale/README.md)
