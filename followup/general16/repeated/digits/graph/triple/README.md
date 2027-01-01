# Two additional shift vectors and seventeen translates

[Fourteen-page draft](triple.pdf) · [LaTeX](triple.tex) · [Arithmetic and construction check](check.py) · [Output](check.log) · [Plan and correction](plan.md)

## Result for real packings

In dimension sixteen let all squared separations be four or lie in $[6,8],[10,12],[14,16],\ldots$. Let mass be 256 times upper uniform number density. At mass at least 15.998 the whole packing lies in at most **seventeen translates of one lattice** with absolutely bounded denominator of its Gram matrix. All shifts can be written with bounded integer coefficients on at most **two real vectors**, after one overall translation. In the case with two independent phase directions, at most nine translates suffice.

Every site is covered, including sites occurring only once. The rational dimension of the span of all site differences is at most eighteen. The [finite exceptions theorem](../finite/README.md) supplies the large translate and the lattice. Its very large denominator bound is unchanged. The new result controls how many other translates can occur and how they fit together. A single rational grid still poses an unsolved problem, and unrestricted optimality remains open.

## Why three independent points are impossible

* Fill every occupied residue of the main grid, retaining the distance phases while allowing short separations. Three independent exterior tests leave at most one eighth of each residue available, so this completion would have mass above 127.
* **Sharp deletion lemma.** For a rational periodic set of mass $m\ge112$ with phases fixed on period classes and either common sine sign, one can delete mass at most one to leave all squared distances even. Section 5 gives an example requiring the loss one at mass 130.
* For two sites of low non-even degree choose a third site seeing both at even distances. If their squared separation divided by two has denominator $q$, the two vectors from this third site force a dual index at least $q^2$ on the common even neighborhood. One can now restrict the denominator, improve the graph norm and repeat. At the end an alternating binary matrix has rank at most two, and a sine comparison handles the remaining sites.
* Returning to the actual packing costs at most one eighth, so the [large even subset theorem](../../../anchor/README.md) forces integrality everywhere. A quantitative form controls the remaining phases by intersections of semicircles on a torus. An estimate on seven odd integers bounds the number of shifts on a line.

The proof needs no numerical search. Run `python3 -ISB check.py | diff -u check.log -` here for exact numerical comparisons, a check of the construction using 480 roots and a finite illustration of the ratio estimate. Structural proofs still need mathematical review.
