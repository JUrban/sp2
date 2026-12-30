# Arbitrary heights over a grid of spacing one

[Eight-page proof](stride.pdf) · [LaTeX source](stride.tex) · [Plan](plan.md) · [The binary cube method](../../defect/cardinal/mean/cubes/README.md)

Use minimum distance two. Each site can have arbitrary height and be within a sufficiently small distance of one of the vertical lines over $\mathbb Z^{15}$. The horizontal movement can vary independently from point to point. Then the upper center density is at most $1/32$, sharply. In two arrays with arbitrary independent positions and orientations this gives the sharp Barnes–Wall bound. Periodic equality requires two complete lifts of extended perfect codes and a nontrivial finite change to such a packing within the arrays loses sites.

The proof orders heights over each unit cube and studies the gap to the point 1024 places farther up the list. With exact labels the gaps are at least one. With small horizontal errors nearly full regions break into layers, and complete adjacent layers have a 35-regular graph of nearest pairs. This pays for the errors after an estimate using infinitesimal rigidity and eight intermediate sites in a three-cube. The allowed transverse tolerance is existential. The [earlier checkerboard cylinders](../tubes/README.md) instead have spacing $\sqrt2$, use 32 arrays and give an explicit tolerance.

## Review

The argument is analytic. As a consistency check the [script](check.py) uses the linear and switched codes in [the Gaussian comparison](../../defect/cardinal/mean/cubes/check.py). It tests the punctured-code identities, contact paths, and recovery of a vertical contact opening by the cube. For the nonlinear code, the 16 different block systems are handled using the system at each endpoint. An initial version of the check incorrectly assumed that these systems agree. The path argument in the proof uses the actual pair of neighboring layers and their Hamming distance, so it only needs the condition at the appropriate endpoint.

With Python 3.10+ and assertions enabled, run

~~~sh
python -ISB check.py | diff -u check.log -
~~~

The proof and its inputs are for independent review. There is no reduction of arbitrary packings to these arrays.
