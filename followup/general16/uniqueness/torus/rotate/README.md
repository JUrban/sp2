# Can averaging the orientation hide the obstruction?

[Five-page paper](rotate.pdf) · [LaTeX](rotate.tex) · [Plan](plan.md) · [Checks](check.py) · [Log](check.log) · [Finite proof](../README.md)

**It cannot.** Allow arbitrary mixtures of the 256-label construction with different orientations and label tables, even signed combinations. Average over a uniform shift in each cell. Require positivity of arbitrary squares of Euclidean pair counts only after mixing. The maximum remains $(7+\sqrt{145})/2$ labels per cell. The Barnes–Wall threshold would be $(4/3)^8$, just under ten. The same test distinguishes a mixture with the known equality examples whenever the torus component has positive weight.

The two squares recover the discrete calculation in Euclidean space.

* A Fourier transform in the displacement of two sites extracts the offending 35-dimensional subspace. An extra spectral multiplier makes each count zero on the known even optima while preserving the calculation on the torus.
* In the second count the displacement must match a frequency. This identifies the exceptional entry in each of 120 frequency tests without choosing any lattice axes.

The result gives a family of rotation-invariant expressions of degree four. In units of minimum distance $\sqrt3$, write $n=16$ times the number density. At or above Barnes–Wall the expectation of (2.3) must exceed 461. Every torus mixture gives zero. Section 5 also gives an ordinary large-cube version. **It remains open how to bound the expression from above for arbitrary packings.** This is a way to challenge candidates for moments, with a precise error allowance.

Run `python3 -ISB check.py` with the parent directory in place. The code counts shortest representatives directly and verifies the two discrete sums and total cancellation on actual cliques, including representatives of all types of size at most four. The arithmetic uses integers in $\mathbb Z[\sqrt{145}]$. The Fourier argument requires independent review.
