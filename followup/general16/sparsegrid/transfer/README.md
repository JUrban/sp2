# Paying for mixed shell excess by counting the same pair at other sites

Updates for outer points with even squared distances to each other are [one and two roots with arbitrary cross distances](words/README.md) and [arbitrary inner configurations with even cross distances](triples/README.md).

[Research draft](transfer.pdf) · [LaTeX](transfer.tex) · [Plan](plan.md) · [Related theorem](../halves/README.md)

Let $L$ be Barnes–Wall of minimum length two. For a packing using $G=L^*$ the theorem gives the sharp density bound with arbitrary periods or none if the following condition holds. At a vacant site let $m$ be the number of centers at squared distance two. The outer centers are those at squared distance three. **Whenever $1\le m\le29$ and an inner center has a partner among these two shells at squared distance five or seven, the outer centers must lie in one coset of $L$.** The coset may vary between sites. Exceptions of zero frequency are allowed.

In particular this permits neighborhoods where the earlier [two-shell bound](../mixed/README.md) allows an excess of 16. In the new count charge a pair at squared distance five with minus one when both sites are inner. Add $1/32$ for every cross pair at squared distance five or seven. The modified count is at most 512 in the specified cases.

* [Page 2](transfer.pdf#page=2) gives the finite-window inequality. Each pair at squared distance five incurs a net penalty $3/16$, and at squared distance seven $1/16$. At periodic equality both distances are absent. The two equations in [the earlier proof](../halves/halves.pdf#page=7) then hold.
* [Page 4](transfer.pdf#page=4) subtracts the part of the second moment used up on an excluded set in one outer coset. The loss is enough for the positive cross charges. The [small checks](check.py) replay the 435 rational comparisons and the final cap comparisons. Run `python -SB check.py` with the standard library. [Log](check.log).
* [Pages 5–7](transfer.pdf#page=5) handle at least thirty inner sites with arbitrary outer points. With no inner sites use the [outer-only theorem](../star/README.md). The geometric reductions and overlap estimates are in [the two-shell paper](../mixed/mixed.pdf).

The mixed inequality with arbitrary occupation of both shells is open. The density problem with arbitrary sites of the reciprocal grid also remains open.
[Numerical test](search/README.md). The joint moment relaxation allows numerical excess already with one inner point. This does not constitute a counterexample to the inequality.
The [individual signed axes](../halves/stabilizer/README.md) have a fractional obstruction even in the two-inner case. A [pair of centers at squared distance five](../kiss/chord/README.md) also has a lower bound on the number of common contacts when their contact stars are near full. Neither computation resolves the general local question.

[Frame estimate](frame/README.md) adds two cases with arbitrary outer phases to the sharp transfer inequality. It also proves the optimal linear window inequality in the presence of a frame or a dominant outer phase with up to three exceptions.
