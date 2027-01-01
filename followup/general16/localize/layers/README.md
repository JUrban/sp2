# Covering, stacking and the cost of a slip

[Eight-page proof](layers.pdf) · [LaTeX source](layers.tex) · [Finite checks](cases.py) · [Plan](plan.md)

These are responses to Sections 5 and 6 of the reader's January 1 memo. We use its scale, where the minimum squared length is eight. The proofs do not use the random searches or require a computer.

* **Deepest holes.** The horizontal Barnes–Wall layer has squared covering radius seven and exactly two deepest offsets modulo the layer. The same covering assertion and the location of the deepest points hold for all 65,536 choices of the checkerboards in this layer. Every point of squared depth above six is within distance one of a unique deepest point. We bound that distance by the depth loss.
* **Stacking.** The sharp bound holds for every stack of these full layers, with independent rotations and translations and variable spacing. For translations of the lattice layer alone, exact unit gaps force Barnes–Wall or its mirror. With rotations there are nonlattice examples. At unit gaps, the general checkerboard family gives all $2^{32}$ choices indexed by the affine parities. The proof gives a sharp threshold below which the checkerboards must agree two layers later after small shifts are removed. A limiting density allows sparse faults.
* **Slip.** Arbitrarily small positive lifts are possible. The least positive *local minimum* is $\sqrt2-1$. There are exactly 56 such local minima modulo translations by the horizontal lattice. The rest of the sublevel set at that cost is a closed topological ball.
* **Single-phase penalty.** Page 8 exhibits a saturated periodic example on the proposed grid with Barnes–Wall density where at **every center** the neighbors at contact distance already rule out a match to any lattice. A sharp penalty for deviations has to allow more than single phases, even if they can rotate.

Rebuild with two passes of `pdflatex layers.tex`. To verify the auxiliary checks, run `python -ISB cases.py | diff -u cases.log -` with Python 3.10 or later. This checks all rounded masks, the block counts, a slip example, the contact numbers and witnesses to failure of lattice closure at all 32 parity types. It has no third-party dependencies.

The whole grid allows arbitrary occupations of all 256 phases. A stacking hypothesis is a substantial restriction. The unrestricted 16-dimensional question stays open.
