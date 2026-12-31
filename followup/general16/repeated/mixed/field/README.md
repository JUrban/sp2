# Quadratic distance ratios and odd primes

## Packing result

[Eight-page proof](prime.pdf) · [LaTeX](prime.tex) · [earlier working plan](prime.md)

At minimum separation two in dimension sixteen, suppose all squared distances $d$ satisfy the following two conditions.

* $pd\in\mathbb Z$ for one common odd prime $p$.
* Either $\sin(\pi d/2)\le0$ for all pairs or $\sin(\pi d/2)\ge0$ for all pairs. The former admits 4 and the bands $[6,8],[10,12],\ldots$. The latter admits $[4,6],[8,10],\ldots$.

Then upper uniform number density is at most $1/16$, attained by Barnes–Wall. If any one squared distance is fractional, the bound is at most $15999/16000$ of this. The result holds without a periodicity hypothesis and without a rank restriction on the odd quotient. The sign condition matters to the proof even for small denominators.

The odd labels form a finite quadratic space. Choose a heaviest affine totally singular flat. Its sites have integer squared distances to each other. Each exterior point has fractional squared distances to the whole flat except possibly on one hyperplane. Binary projections bound the cost of the missing incidences. The finite-field result below controls how many odd labels a projection can carry. A second incidence on the heaviest hyperplane and, in the ternary case, a third on a codimension-two flat close the estimate.

Main dependencies are the [phase estimates](../rectangles.pdf), [saturated determinant and grid bounds](../planes/planes.pdf), [ternary root counts](../../three/thirds.pdf), [large integer subset theorem](../../anchor/large.pdf) and [integer theorem](../../odd/integer/integer.pdf). The [real anchor argument](../../anchor/anchor.pdf) is needed even when one exceptional site has zero limiting mass.

## Finite-field result

[Four-page proof](ratios.pdf) · [LaTeX](ratios.tex) · [idea](plan.md)

For a split nondegenerate quadratic form on $2r$ variables over any odd finite field of order $q$, more than $q^r$ points guarantee every nonzero ratio of nonzero quadratic distances. The bound is exact by a totally singular $r$-space. There is also a quadruple count, a nonsplit bound and a rigidity statement at the threshold over prime fields.

Compare [Iosevich, Koh and Rakhmonov, Corollary 1.7](https://arxiv.org/pdf/2301.12021#page=4) for a sufficient size $4q^r$, and [Iosevich, Shparlinski and Xiong, Theorem 1(ii)](https://research-management.mq.edu.au/ws/portalfiles/portal/64108722/Publisher%20version%20%28open%20access%29.pdf#page=2) for square-valued distances. These are comparison points for the draft, with no priority claim. An 11-site example in nonsplit ternary four-space shows why the type distinction matters.

## Reproduction

Run in this directory with Python 3. No external Python packages are needed for these three checks.

~~~sh
set -eo pipefail
python -ISB check.py | diff -u check.log -
python -ISB prime.py | diff -u prime.log -
python -ISB repeat.py | diff -u repeat.log -
~~~

* [check.py](check.py) tests the finite-field formulae on 426,064 small instances and checks the ternary example. The theorems in the finite-field paper are analytical.
* [prime.py](prime.py) checks 1,605 determinant comparisons, the large-prime range and the arithmetic of the two small grid cases using rational bounds.
* [repeat.py](repeat.py) repeats the determinant elimination with a wider parameter set, different rounding and 5,043 fixed intervals.

Both papers are research drafts. The finite checks test the stated comparisons. The reductions and the use of earlier papers need mathematical review.
