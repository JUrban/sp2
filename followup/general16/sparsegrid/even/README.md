# Local stability on 136 classes in the dual of Barnes–Wall

[Eight-page proof](even.pdf) · [LaTeX source](even.tex) · [Coordinate check](frames.py) · [Plan](plan.md)

Let $L$ be Barnes–Wall, minimum length two. Use the points of $L^*$ with even squared norm. There are 136 classes modulo $L$ and squared **distances** between points can be odd.

* The sharp number density bound $1/16$ holds with arbitrary occupancy, without periods. There is a proportional volume cost for regions where the packing fails to agree locally with any periodic pattern of density $1/16$ and even squared distances.
* Periodic equality implies all periods $2L$ and all squared distances even. Each of the 135 nonzero classes at first gets its own periods, forced by opposite pairs at vacancies. For two classes of odd difference, the sum of their period lattices contains $2L$.
* [Page 3](even.pdf#page=3) gives an inequality for **every** periodic packing on the full dual, with a term involving the correlations of fluctuations over $2L$. If these vanish at every shift of odd squared norm the sharp bound follows. The proof applies [the finite test](../torus.pdf) to the mean and [the modular Fourier pair](../../../solo16/modular.pdf) to the fluctuations.
* [Pages 6–8](even.pdf#page=6) show that the integer span of any periodic equality pattern with even squared distances through zero contains a copy of $L$. This use of the classification in Theorem 4 of the modular paper avoids the computer calculation needed for the stronger [sandwich assertion](../../reflectcode/sandwich/README.md). Containment in the span alone suffices for the [half-circle result](../../defect/wide/README.md).

Run `python -ISB frames.py | diff -u frames.log -` with Python 3.10 or later. This checks all 135 frames and the 4320 pairs of frames whose labels have odd difference, including the 32 distinct residues in each case. The proof itself does not require the script.

The 120 other classes in the reciprocal grid remain outside Theorem 1. No general density conclusion is known here for a positive value of the correlation term in Proposition 2.
