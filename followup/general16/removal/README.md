# Removing exceptional squared distances

[Eight-page research draft](removal.pdf) · [LaTeX source](removal.tex) · [Initial plan](plan.md) · [Directional extension](cone-plan.md) · [Research notebook](../NOTEBOOK.md)

## Consequence for general packings

In dimension sixteen let $A$ be the centers in any ball of radius $R\ge1$ in a unit ball packing. Count the ordered pairs in $A$ with squared distance in one of
\[
  (4m+2+\epsilon,\ 4m+4-\epsilon),\quad m=1,2,\ldots .
\]
Call this count $M$. For some fixed positive $\epsilon$ and $C$ the following bound holds
\[
  16\#A\ \le\ \operatorname{vol}(B_R)+C R^{15}+C\sqrt M .
\]
There is also a positive local stability term on the left. If a sequence of balls witnesses density strictly above $\pi^8/(16\cdot8!)$, a positive fraction of **all** pairs must violate the distance test. Even inside any prescribed cone of positive opening angle and at distances comparable to the ball radius there must be a positive fraction. The constants for this last result depend on the excess and the opening angle.

The [distant-pairs theorem](../distant/README.md) applies to much sparser test regions and gives disjoint pairs, with a linear count in the number of centers. Neither argument rules out a configuration that has many violations. The principal step toward the sharp unrestricted result would be to control their contribution, or find some other certificate that treats the case of many violations.

## General removal proof

Theorems 1 and 3 allow two sets and arbitrary offsets on the rows and columns. In any fixed dimension, for separated sets of at least $cR^d$ points in a radius $R$ ball, count pairs with squared distance modulo a fixed period outside a prescribed closed set. Delete at most $C\sqrt M$ points from each side. All remaining residues can be put within any fixed positive tolerance of the allowed set. The example in Section 4 attains the square-root order for general removal.

The proof rounds to a grid with $O(R^{2d})$ points. A Fourier argument and a four-step path count give a large subset with few distinct differences. The indicator of a sumset has many large Fourier coefficients almost constant on the original set. These characters control all rows with few violations. A second application gives bounded partitions of both sides with small variation on each rectangle. A bad rectangle must have a small side. For the directional assertion one needs three occupied cells, then a count of pairs in thin parallel tubes.

The finite argument is self-contained. The packing consequence uses [modular stability, Section 6](../../solo16/modular.pdf) and does not depend on the directional proof in the earlier paper. The density constants are existential. No numerical solver is used. The draft is open for independent mathematical review.
