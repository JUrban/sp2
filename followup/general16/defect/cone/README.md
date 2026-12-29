# A linear bound from sparse directions and scales

[Ten-page proof](cone.pdf) · [LaTeX source](cone.tex) · [Original plan](plan.md)

## Result

Scale an open unit ball or cube by $R$, and normalize displacements by dividing by $R$. Take an open symmetric set $U$ of nonzero normalized displacements accumulating at zero. Every point on the boundary of the unit window must be able to reach its interior by a displacement in $U$. Then a **fixed finite collection of balls** in $U$, with closures away from zero, suffices for the following result. One can use the whole of $U$ as well.

Consider $n$ sites of separation two or more. At each site count partners in the tested directions and scales with squared distance in an interval
$$
          (4j+2+\epsilon,\ 4j+4-\epsilon),\qquad j=1,2,\ldots .
$$
Let $b$ count sites where this exceeds $\delta n$. For some positive constants depending on $U$ and the window, the region's volume is at least $16n-C(R^{15}+b)$. The theorem also gives a positive cost for average local discrepancy from periodic equality patterns with even squared distances. Thus the error in number density is at most linear in the fraction of failures among all ordered pairs, plus a boundary error.

For a ball one may choose any double cone with nonempty interior and within it any collection of open radial intervals accumulating at zero. In a cube one may even take tiny open neighborhoods of a sequence of nonzero displacements along the first axis tending to zero, with their negatives. The neighborhoods can shrink as fast as desired. No effective size is given for $\epsilon,\delta$ or the finite collection of required tests.

## How to read the proof

* Pages 3–4 use [the three-set lemma](../../removal/removal.pdf) and [the modular stability theorem](../../../solo16/modular.pdf) to recover locally accurate patches at all but a vanishing fraction of sites, along a sequence approaching the hypotheses. Positive measure sets in the normalized window have triples with all three displacements tested. This follows by two small translations.
* Page 5 adapts the [half-circle comparison](../wide/README.md) to displacements in the prescribed open set. Both endpoints are detected even at an exceptional site, given that its failure count in the tested region is small.
* Pages 6–8 obtain a common grid in each of a fixed number of regions. At a density point of the row classes, the test between three smaller balls gives a near-even test on the whole retained set. Apply [the rounding estimate](../linear/linear.pdf). Three long bases and polarization improve precision enough to recover all sites in the target region by comparison with the rounded sites.
* Pages 9–10 align the placements on all overlaps. **Under a maximum degree condition at near-target density**, a single motion fits the whole packing to a lattice with dyadic squared norms to within $1/R$. Locally only the 136 even classes of the [reciprocal grid](../../sparsegrid/even/README.md) are needed, yielding a sharp count with a boundary and stability term.

This improves the exponent $1/17$ in the [earlier cone estimate](../../removal/README.md) to one, with a different choice of constants and test regions. It does not show that arbitrary packings can pass any of these tests.
