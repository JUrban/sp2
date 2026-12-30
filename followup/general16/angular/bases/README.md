# A finite moment bound and stability at 288 centers

[Thirteen-page paper](bases.pdf) · [LaTeX](bases.tex) · [Research plan and development](plan.md)

[Extension and recovery from moment data](design/README.md) improves the midpoint tolerance to $1/2000$ and gives a separate result without prescribed pairs.

At minimum separation two in dimension sixteen the minimum sum of squared distances to the centroid of **288 centrally symmetric points** is 768. No radii are prescribed. The same conclusion holds when one can pair the points so that every midpoint is within $10^{-10}$ of the centroid. Equality forces all squared radii to be $8/3$ and the 144 lines to form nine orthonormal bases with all products between bases of magnitude $1/4$. Theorem 2 gives linear stability, including a local result with no symmetry requirements.

[Cohn, de Laat and Leijenhorst](https://arxiv.org/abs/2403.16874) proved optimality, uniqueness and universal optimality of the Nordstrom–Robinson spherical code with the points constrained to a sphere. Our description by bases is self-contained. Their uniqueness gives uniqueness up to isometry. The minimum moment without any pairing or proximity assumption is open here, as is unrestricted density. These are research drafts awaiting review.

## How to read the proof

* **Pages 3–8** prove the lower bound for antipodal pairs. The fourth moment tensor controls the second moment measured with different radial weights. The quadratic bound on the number of short lines is used only after converting the angular sum to one-variable costs. The scalar lemma is checked on page 13.
* **Page 9** recovers the exact bases by rounding the Gram matrix to multiples of a quarter. The rounded matrix divided by nine is a projection.
* **Pages 10–12** allow the two points in each pair to move independently. In particular page 10 handles translations of the pairs using a third order tensor. The same calculation works on any nine unbiased bases, without classifying them.
* [Earlier finite results](../finite/README.md) handle up to 32 points without a symmetry assumption. They use a different argument.

## Reproduce

~~~sh
python3 -ISB check.py | diff -u check.log -
python3 -B symbolic.py | diff -u symbolic.log -
~~~

The [first check](check.py) uses standard Python 3.10 or later. It also checks the coordinates and the elementary logarithm estimates. The [second check](symbolic.py) uses SymPy and verifies the two decompositions and the pointwise estimates independently by symbolic expansion. Either polynomial calculation suffices with the argument in the paper. Neither uses floating point estimates or invokes a solver.
