# Two forbidden squared distances on the reciprocal Barnes–Wall grid

**[Update](one/README.md)**. The exceptional family is settled. The sharp bound holds with only squared distance five excluded. This earlier proof gives the signed-axis and coordinate lemmas.

[Proof](halves.pdf) · [LaTeX](halves.tex) · [Plan](plan.md)

Consider arbitrary unit ball packings with centers in the dual of Barnes–Wall of minimum length two. If **squared distances five and seven are absent**, the number density is at most $1/16$, sharp. This does not assume periods or linearity. It suffices that both kinds of pairs occur with zero density.

* In the [local theorem](halves.pdf#page=2), the weight $16m+n$ of the inner and outer populations at a vacant site is at most 512. Equality forces $12\sum P+\sum Y=0$. In the mixed case we only need even squared distances involving the inner points.
* The [coordinate change](halves.pdf#page=3) makes the inner points signed pairs of coordinate vectors. This works whenever their labels span a totally singular space of rank below four or have even projection rank. For the other family the hypotheses force the [parity case](../star/maximum/maximum.pdf#page=6).
* In these coordinates one can allow squared distance seven as well. If the outer points sharing a signed unit entry avoid squared distance five, then they all share one more nonzero coordinate. The proof uses the parity of an odd sum of their labels. A projection bound at the two shared entries leaves room for at most sixteen. Each inner point consumes sixteen slots in total.
* [Page 7](halves.pdf#page=7) states the remaining exception to allowing seven in the density theorem. A mixed neighborhood must have inner points spanning binary rank four with odd projection rank and a pair at squared distance seven across the two shells.

The density theorem with these hypotheses is analytic. [Page 8](halves.pdf#page=8) quantifies the price of defects even without them. On the right of $131072|X|\le512\,|G\cap B_{r+\sqrt3}|$ for a packing in the radius $r$ ball, add 102 per unordered pair at squared distance five and 2 per unordered pair at squared distance seven. The coefficient 102 uses the [outer-only theorem](../star/README.md). With 438 one can omit that dependency.

For the multiplicities in the optional defect estimate run `python -SB check.py` here. The [checks](check.py) require only integer arithmetic. [Output](check.log). The unrestricted problem even on this entire grid remains open.
