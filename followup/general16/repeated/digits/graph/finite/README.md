# A finite list of rational exceptions

[Ten-page proof](finitebands.pdf) · [LaTeX](finitebands.tex) · [Numerical inequalities](check.py) · [Plan](plan.md)

Consider packings in $\mathbb R^{16}$ with all squared separations in $\{4\}\cup[6,8]\cup[10,12]\cup\cdots$. For this page mass means 256 times upper uniform number density. Barnes–Wall has mass 16.

**Sharp theorem with finite exclusions.** Put

$$b=2\operatorname{lcm}(1,\ldots,17000),\qquad U=b^{25},\qquad D=U^{512^U},\qquad J=D^{50}.$$

Exclude only the noninteger rational squared distances $s\le J$ of reduced denominator at most $J$ inside the given bands. The packing then has ball density at most $\pi^8/(16\cdot8!)$. At mass at least 15.998 all its squared distances are integers. Irrational distances in the bands are unrestricted in the hypothesis, as are rationals of large enough size or large enough denominator.

**What remains true without the exclusions.** At mass at least 16 an actual subset of mass above 15.904 has all its squared distances in $\frac1q\mathbb Z$ for a single integer $q\le D^3$. If the original packing has any nonintegral squared distance at all, this subset has a matching of exceptional pairs covering mass above 0.003. Some fixed exceptional displacement repeats on a set of positive upper uniform density. The paper gives a slightly weaker version for mass at least 15.998.

The cutoff is impractically large. This supplies a necessary feature of any counterexample within the bands. It leaves open both the sharp theorem for these bands alone and the unrestricted problem.

## How the proof works

1. Use the [non-even graph estimate](../mixed.md) to find a substantial subset with an absolute common denominator. Two Fourier frequencies on that subset bound the number of translates of its dual lattice that can hold any site.
2. Eliminate short integer relations among the translating vectors, absorbing each into a finer lattice. There can be only a bounded number of steps. On the final lattice a product of Fejér kernels shows that the surviving phases fill a torus up to a small explicit error.
3. Enlarge phase supports slightly and trim them to satisfy the exact semicircle rules. Apply the [ordering argument](../../../cross/offset.pdf) on the torus. This works even if the original translations all had finite orders.
4. Repeat a single large cube with periods that preserve the sine sign against every site on the extracted grid. The [stability theorem](../../../anchor/large.pdf) and [even subset theorem](../../../anchor/anchor.pdf) force all distances to be integral, provided the cube reaches the stated density and avoids the finite list.

Run `bash check.sh` here with Python 3, SymPy and NumPy to compare 83 logs from this and earlier work. The new proof uses only analytic estimates. The local script checks its numerical inequalities by rational arithmetic without computing $D$ or $J$. No script verifies all the reasoning.
