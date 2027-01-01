# A packing at Barnes–Wall density without an eight-dimensional base of density one

[Eight-page draft](base.pdf) · [LaTeX source](base.tex) · [Independent integer checks](check.py) · [Expected output](check.log) · [Initial plan](plan.md)

The minimum distance is two. This answers C2 of the second January 1 reader memo and obstructs its proposed local lamination C3. It gives **no improvement to the general density bound**. The packing is inside the even unimodular checkerboard grid and therefore also on a reciprocal Barnes–Wall grid. All squared distances are even. It does not contradict the proposed cost for certain odd pairs.

Use the integer lift of an extended Hamming code on 16 coordinates and the half-integer lift of another. Permute the coordinate labels on one half by inversion in the field of order 16 with zero fixed. The resulting packing is saturated and has center density 1/16.

* **Global obstruction, pages 2–4.** Every locally finite orthogonal projection to eight dimensions has density at least **3/2**. A coordinate plane attains this. The proof counts independent sets of columns in a binary generator matrix. No eight-dimensional packing theorem is needed.
* **Large pieces, page 5.** Fix any constant below 3/2. For all sufficiently large samples in balls, the projected count divided by projected volume still exceeds this constant, uniformly over orientation. One can discard a positive fraction of sites, move the rest by a small amount and even require a positive separation for the projected sites counted. All three tolerances depend on the requested constant.
* **One star, pages 5–7.** Even after independent motions of size $10^{-7}$, the center and its 4320 contacts cannot project to any subset of minimum distance $\sqrt2$ in an eight-space. The proof rounds the projection using three contact moments. This rules out proximity to a piece of a packing with full parallel $\sqrt2 E_8$ fibers, even if their orientations vary.
* **A finite root certificate, page 8.** On $E_8$, weight one at the origin and $1/16$ at each root gives total weight 16 and independent-set weight at most one. A quantitative form bounds the number of failed doubled-root periods by the local slack. Compare the earlier equality argument in the [even-distance theorem](../../../solo16/modular.pdf).

For C3 it matters which definition is used. A finite patch automatically projects to a set of asymptotic density zero. A test on finite samples needs a local count, separation or a prescribed fiber structure. Allowing arbitrarily small test balls can also make a local condition vacuous. The counterexample concerns meaningful large-window versions, and all radii at least four for the separated-base version.

## Reproduction

Run `python -ISB check.py | diff -u check.log -` with Python 3.10 or later. This checks all 65,536 restrictions of the two check systems in two ways, by binary rank and by counts of vanishing words. It checks the rank-case arithmetic, the component bound, the contact moment coefficients and the rounding error budget. The geometric arguments are in the paper. Rebuild with two passes of `pdflatex base.tex`.
