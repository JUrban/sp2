# Can local additive structure suffice?

**[Locally varying lattices](varying.pdf) · [LaTeX](varying.tex)**

In a unit ball packing in dimension sixteen, suppose that from each site
all vectors of squared length **less than 15.7** fit within a fixed
sufficiently small error of some packing lattice. This lattice can have
any shape and rank, can vary from site to site and can have arbitrary
vacancies. Then the upper density is at most
$\pi^8/(16\cdot8!)$. For periodic equality the packing must be
Barnes–Wall.

The test can be skipped at sites whose Voronoi cells have at least
$16+\alpha$ volume within squared radius $157/40$, for a fixed positive
$\alpha$. Theorem 1 bounds the cost of exceptions. The new constants
for the errors and the volume margin are existential. We have no argument
that the hypothesis follows from density.

## Two inputs

* **[Truncated cells](truncated.pdf) · [LaTeX](truncated.tex)**.
  At zero error the truncated Voronoi volume at each passing site is
  at least sixteen. This applies to any individual site, even when
  nothing is known about the rest of the packing. The proof uses
  [lattice optimality](../../../solo16/single/README.md) and just
  $10.48$ volume per center from the earlier
  [unrestricted bound](../../../solo16/universal/README.md).
  These dependencies need independent review. The larger-radius
  version in Theorem 1 works in every dimension with no numerical input.
* **[Two steps to additive closure](midpoint.pdf) · [LaTeX](midpoint.tex)**.
  A separate theorem in every dimension. Draw a graph on separated
  points. For each pair require the average of all intermediate points
  of two-step paths between them to be their midpoint. Include equal
  endpoints. For bounded edge lengths this forces every component to
  be a lattice in its affine span. The proof allows product weights
  and includes an identity for the error in terms of four-step walks.
  In dimension sixteen, drawing edges to distance four and allowing
  small midpoint errors suffices for the sharp density bound by
  Corollary 2 of the first paper. There is no saturation requirement.

## Review

The only new finite computation is the box tail in the truncated
volume argument. From this directory use Python with assertions
enabled. No packages are needed.

~~~sh
set -eo pipefail
python -ISB box.py | diff -u box.log -
python -ISB box_cross.py | diff -u box_cross.log -
~~~

The two checks use different subdivisions, rational bounds and forms
of the recursion. Neither rechecks the input papers. The key analytic
steps in the local theorem are the derivation of the contact rows in
Lemma 4, cancellation under changes of root in Lemma 7, and the
geometric growth contradiction in Section 6. The midpoint argument
uses operator-norm analytic conjugations on infinite graphs.

## Notes

[Return probabilities](plan.md) · [Trace inequality](commutator.md) ·
[Closure](closure.md) · [Truncated volume](volume.md) ·
[Contact stretches](strain.md) · [Vacancies](layers.md) ·
[Improved cutoff](radius.md)
