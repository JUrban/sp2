# Summable mismatch, including modulo periods

**[Improved decay from the sixth moment](../../../../defect/cardinal/inverse/global/hard/tails/README.md).** Gaussian decay with two unbounded directions, exponent above 8.5 with no periods. A strict loss statement for a weighted version now applies even with infinite tails of displacements. The ordinary sign is still open.

[Eight-page draft](exterior.pdf) · [Source](exterior.tex) · [Proof path](plan.md) · [Relative duality](../README.md)

This handles the atomic measures in the [preceding paper](../relative.pdf). In a packing of minimum distance two and covering radius at most six, sum the mismatch of each fixed-size patch with the known even optima. The initial comparison allows a different optimal model, rotation and translation at every site. One may sum modulo any lattice of periods of rank below sixteen, including no periods at all. Suppose the sum is finite.

* **At least two directions left unbounded.** The same translated and rotated optimum fits the entire exterior. Its displacement errors decay like $\exp(-c R^\gamma)$ for some $\gamma>0$ in transverse radius $R$. With no periods imposed one can take $\gamma=4$. We do not know that the errors vanish identically beyond a finite radius. The total relative volume is exactly sixteen times the integer number of missing sites after matching the exterior.
* **A single unbounded direction.** There can be different models at the two ends. A reflected double of a long slab gives a periodic packing with period volume minus sixteen per site tending in total to twice the charge of this interface.
* **All period ranks.** Negative charge gives a periodic improvement. A zero charge on a nonreference gives periodic packings defeating any uniform linear stability proportional to mismatch. Neither possibility has been ruled out. By the easy finite edit construction, the nonnegativity test on these examples already includes the whole unrestricted conjecture.

## Main proof points

1. On the quotient, summability controls the variation of the local frames. Even after the orientations agree at infinity, local translation parameters could drift. Lemma 3 uses a common random endpoint of two transverse segments and a separate infinite ray starting there. The borderline dimension for this calculation is two. The argument does not assume an identification of all sites on the exterior in advance.
2. In Lemma 4 the local mismatch controls a second difference along a bi-infinite contact line by symmetry. Summation by parts pays for the nonlinear error along that same line. A fourth design moment provides enough lines avoiding the core to amplify decay repeatedly.
3. A seam error of unspecified order tending to zero would not suffice for periodization, because the number of sites in the cell diverges. Check the rates in Sections 5 and 6 separately.
4. Corollary 7 uses the atomic part of the invariant law. A nonperiodic interface with infinitely many inequivalent tangential sites may give a nonatomic law. The proof does not cover every such law.

Arithmetic checks are in the [shared script](../check.py). The argument is analytic and still needs independent mathematical review.
