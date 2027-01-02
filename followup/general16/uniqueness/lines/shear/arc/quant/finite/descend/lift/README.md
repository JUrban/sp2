# Rigidity through marked contact data

[Ten-page proof](lift.pdf) · [LaTeX](lift.tex) · [Plan](plan.md) · [Small arithmetic checks](check.py)

The [absolute-error result](../README.md) needed either a new geometric inequality on actual configurations or the ability to realize one contact star, given a short extra marked site. Here that geometric input follows from a bounded level of **marked moment positivity**. At the two marks only the contact annulus matters. At most 128 sites in all are needed. This is a sufficient budget. We have no minimality claim for the order.

In particular the bound is sharp for this hierarchy if squared distances in some fixed ball are sufficiently close to even integers. For any stationary data meeting the hypotheses with at least Barnes–Wall density, some fixed fraction of the absolute error must be at **definite deviations** in that ball. Small balanced shifts in the two directions cannot suffice. There is no lower bound on the frequency of those definite errors, and this result does not exclude strict excess for unrestricted data.

## Points to check

1. Theorem 1 is a local statement about a pair and its surrounding contact measures. The cost uses only moments through order two at this pair. The higher moments are used to condition successively. On appending a mark we retain the same prelimit coordinates of all previous marks on a subsequence and can require the new limiting support to be included in the old one.
2. The lattice containing the support is obtained using at most 32 fixed contacts. There is no assumption of simultaneous realization. The limiting contact distribution and its second moment satisfy the equalities in a polynomial bound, forcing design moments, antipodes, and incidence conditions even with fractional weights.
3. Check how the [classification and rigidity proof](../../../../../../../../../solo16/stars/README.md) changes under conditioning. In the first lattice the signed-block argument uses at most one extra witness at once after pinning the signs in one block. In the second, the two transverse affine maps are determined by the two base frames. A single further frame and at most four additional pure points suffice for comparisons. The old positions are used to combine the equations from different branches.
4. The corollary invokes Sections 4–5 of the previous paper. The conclusion uses the fourth-order quadratic comparison and ordinary first and second contact moments. The local extensions at distinct marks do not need to be chosen jointly.

For a reproducibility check run `python3 -B check.py` with SymPy. This verifies small polynomial coefficients and the indicated arithmetic. The argument about conditional measures and separate extensions is analytic and needs independent review. Two passes of pdfLaTeX build the paper.
