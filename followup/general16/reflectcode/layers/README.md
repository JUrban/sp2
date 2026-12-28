# Thirteen short directions in dimension sixteen

[Five-page paper](layers.pdf) · [LaTeX](layers.tex) · [Arithmetic checks](check.py) · [Log](check.log) · [Full frame lemma](../frame/frame.pdf)

**Theorem.** A full lattice in dimension sixteen with no three distinct points mutually closer than two has covolume at least eight if it contains thirteen antipodal pairs of squared length at most two. Equality characterizes the lattice $\sqrt2(\mathbb Z^{16}+\mathcal R/2)$ from the affine functions on four bits. This gives the sharp upper number density $1/16$ for any subset of such a lattice at separation two. No lattice optimality result in dimension sixteen is used.

* A nonempty subset of orthogonal vectors of length $\sqrt2$ whose half-sum belongs to the lattice already suffices for the bound. There must be at least eight terms. Choose a minimal relation and project away its directions. Classical bounds through dimension eight apply, and equality in the projection uses $E_8$.
* If the thirteen classes are independent modulo twice the lattice, the covolume is strictly above **8.22**. A shift and its double must both satisfy a restriction on their nearest two representatives. This yields a trigonometric inequality and a short Fourier proof on a product of a torus with three-dimensional space.

**Six independent translates.** In the [remaining rank-five case](../twoextra/README.md), at least 37 lines of four-set type of square at most two, or at least 41 lines of any type in this range, suffice for volume per site at least $64/3$. In particular any counterexample has at most twelve such four-set lines omitting each given index. Their classes must be independent modulo twice the corresponding index-two sublattice.

Run `python -ISB check.py` from this directory to repeat short arithmetic checks. The proof on paper is self-contained apart from the cited classical results and the [earlier frame argument](../frame/README.md).
