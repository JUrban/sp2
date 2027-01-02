# Two exact lengths in a densest packing

[Seven-page proof](springs.pdf) · [TeX](springs.tex) · [Initial plan](plan.md) · [Earlier selection theorem](../README.md)

Use minimum distance two in any dimension. Write $R\ge3$ for a single prescribed distance. One can choose a packing of the true maximal density so that every finite patch with exterior fixed has both properties below.

* The distance rows of the pairs at exactly two and exactly $R$ have full column rank.
* Fix the list of the pairs shorter than $R$ and the two exact lists. Minimize the sum of squared lengths on the shorter list subject to **upper** distance bounds on the exact lists. The placement is the unique minimizer, even in a larger Euclidean space with the same boundary. This is a convex problem.

For dimension sixteen take $R^2=10$. This gives two even squared lengths, an input to possible arithmetic arguments. It puts no integrality hypothesis on any of the other distances. The packing can be completely saturated, meaning no finite change gains a ball.

## Actual contacts

Theorem 2 makes a different choice with a countable set of additional rational squared lengths arbitrarily close to four. Every first-order motion of finite support that preserves or opens all actual contacts is zero on every site having a contact. Every nontrivial contact component is infinite. The last part of the theorem gives a packing with these properties and a bounded global equilibrium stress of maximum one on actual contacts.

This still allows isolated centers and a stress carried by a sparse subset of the contacts. The selection with a global stress has uniform optimal density. Complete saturation was proved only in the first two selections.

## Review

The argument uses no prior project theorems or computational certificates. Check these steps in particular.

1. In Lemma 3 a count-preserving finite replacement is selected in the actual limiting law. A feasible replacement involving exact tangencies need not persist from the limit back to approximants.
2. On page four the same short graph plays two roles. Every finite set has a strictly short edge to the exterior. Hence any nonzero motion changes some such relative velocity. This gives strictness in both the second derivative and the convex reconstruction. The active rows determine the rank. Omitting the quadratic objective in the reconstruction would lose an essential term.
3. In the last construction the approximants have **no exact contacts**. The first derivatives of the cusp penalties get large enough to retain a nonzero stress in the limit. The strict opening of any moving contact in a straight-line motion is what allows passing to this limit.

Independent review is needed. There is no new numerical density bound.
