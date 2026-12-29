# Local counts with different choices in different balls

[Eight-page research draft](windows.pdf) · [LaTeX](windows.tex) · [Original plan](plan.md)

Use centers at mutual distance at least two. Theorems 1, 2 and 10 give the sharp density and a stability bound even with a different choice on each test ball. The common ball radius and allowed errors are existential. On each ball any of the following works.

* All centers are near the union of **two copies of** $\mathbb Z^{15}\times\mathbb R$. The two arrays of parallel lines can have independent orientations, offsets and arbitrary partial occupancy. All heights are free.
* All centers are near an index-two sublattice of Barnes–Wall together with its set of deepest holes.
* Every site of an index-two sublattice in the ball is near a center. There is no test on further centers.

On finite regions one pays for failures in proportion to the volume of unsuccessful windows, plus a surface term. In particular these results do not imply that a dense packing passes one of the tests.

For one fixed lift of **any** extended perfect binary code of length sixteen, the third test with the lift in place of the sublattice works with explicit error $1/80$ throughout space. Corollary 6 needs only the first four pages. For a fixed index-two sublattice see also the [hole theorem](../backbone/README.md).

## What to check

1. On a full horizontal binary cube a height-one strip holds at most 1024 centers. Saturation forces common parity in the strip. At a change, every point must leave at once. Coordinate balance synchronizes the phases across adjacent cubes. Saturating the diameter-three sets in binary Hamming distance then gives the periods. This proves much more at equality than the box count alone.
2. Lemma 5 bounds the distance to the lift even for nonlinear codes. The sets of four changes from any codeword cover triples exactly once. After a single bit error the 35 correcting triples avoiding that bit give the needed mean cost.
3. Theorem 7 is independent of dimension and lattices. It gives one strictly positive radial averaging function for a bounded family of signed convolution estimates. Strict positivity after division by the Fourier transform is needed everywhere. Keeping a polynomial tail through a low-frequency smoothing is useful here.
4. Lemma 8 uses the [classification of deepest holes](../backbone/half.pdf) only for the last two tests. The proof for two line arrays does not depend on that classification. For the localization in Lemma 9 check the estimates preceding the sign test in [Section 6 of the modular paper](../../../solo16/modular.pdf) and the moment cancellation against a smooth cutoff. The order of choosing constants in Theorem 10 lets a fixed strictly positive loss absorb the overlap errors.

Run `python3 check.py` in this directory to reproduce [the arithmetic checks](check.log) with integer and rational arithmetic in the standard library. The geometric and analytic arguments are for human review. They do not use optimality among lattices.
