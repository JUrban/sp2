# Finite-range comparison

[Five-page paper](finite.pdf) · [LaTeX](finite.tex) · [Exact constants check](check.py) · [Quadratic comparison](../README.md)

Use minimum distance two. There are absolute $R,C$ such that in every stationary packing at number density $\rho\ge1/16$, the excess $16\rho-1$, mean contact stretch, mean contact count discrepancy and spectral cost together are at most
$$
     C\int_{|x|\le R}\operatorname{dist}(|x|^2,2\mathbb Z)^2\,d\eta(x).
$$
Here $\eta$ is the mean site count from a typical site. The same holds for the fourth-order moment relaxation. The paper includes a finite-cube version with no assumptions about stationarity. Both constants are existential.

Transport the square root of the squared error along a contact line with an extra moving point. Two steps of different size recover the original error by a second difference of squared distances. The exponent in the resulting growth bound is independent of the weight chosen in the quadratic comparison. Taking weight exponent 200 against growth at most 180 permits absorption at finite radius.

Run `python3 -IS check.py` for the arithmetic of the contraction. Rebuild the paper with two passes of pdfLaTeX. The argument requires independent review, including the preceding proofs.

See [absolute errors at every radius](descend/README.md) for a strengthening on actual packings using rigidity of integral contact stars.
