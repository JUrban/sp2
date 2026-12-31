# Quarter squared distances on two fine grids

[12-page proof](selections.pdf) · [LaTeX](selections.tex) · [Working notes](plan.md) · [Endpoint calculation](endpoint.md) · [Costs](prices.md)

For a two-separated subset of a translate of $U/\sqrt8$ where $U$ is even unimodular in dimension sixteen, assume either $\sin(\pi d/2)\le0$ throughout or $\sin(\pi d/2)\ge0$ throughout for squared distances $d$. Then **upper number density is at most $1/16$**. An odd quarter among the squared distances gives **less than $1599/1600$ of Barnes–Wall density**. The first bound is sharp over the class.

The substantive case here is the complementary sign $\le0$. These grids include every full-dimensional quarter-distance case where $\sqrt8\,\mathbb Z(P-P)$ has determinant a power of four, by [the embedding argument](../../odd/layers/outside.pdf). Other grids and the unrestricted problem remain separate. The proof uses the [half-integral theorem](../../half/cover/README.md) only to finish when there is no odd quarter.

## What changes at this level

* A top conflict allows two consecutive levels in each fixed residue modulo one. Counting the first two lifts separately loses a factor of two. Pairing first lifts uses the sign restriction **within** a label to remove that factor.
* When a high bit can flip, both choices pass just at even squared distances. Expanding over those events gives character prescriptions. We count the image ranks on passing to the next quotient, retaining the gains when tests share directions.
* The same upper-level witnesses force smaller masses on some middle labels. This supplies a term $-l/4$ in Lemma 7. A single additional occupancy comparison [using both $E_8$ factors](../../anchor/phase/coupled/README.md) brings the required even mass down to 12.48.

## Verification

The following check the odd-quarter case. Use Python 3.10 or later with assertions enabled. The main verifications need only the standard library. The second occupancy verification uses NumPy.

~~~sh
set -eo pipefail
python -ISB bounds.py | diff -u bounds.log -
python -ISB again.py | diff -u again.log -
cd ../../anchor/phase
python -ISB verify16.py | diff -u verify16.log -
python -ISB coupled/check.py | diff -u coupled/check.log -
python -B -c 'import audit; audit.check8(True)' | diff -u coupled/audit.log -
~~~

The main comparison covers 729 tuples and 404919 sorted lists before caching. The second calculation enumerates the original rank expressions and assignments of discounted costs and verifies a bound below 15.96 on the remaining cases. Both are exact. They check the finite comparisons of the paper. The mathematical reduction is a research draft for review.
