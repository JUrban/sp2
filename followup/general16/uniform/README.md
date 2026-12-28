# Finite lists of lattice shapes for a spectral exclusion

[Eight-page research draft](uniform.pdf) · [LaTeX](uniform.tex) · [Initial plan and revision](plan.md) · [Prerequisite paper](../gap/gap.pdf)

**The conclusion.** Fix the dimension, a minimum separation and a nonempty open arc omitted by the limiting squared frequencies modulo two of the counting measure. Then every such set is a disjoint union of a bounded number of grids, meaning translates of full lattices. The possible lattice Gram matrices in suitable bases form a finite list, with scales included. Orientations and shifts can vary. In particular only finitely many densities can occur. For rational input a finite procedure computes the attainable number densities exactly. The bounds in the proof are very large. General optimality in dimension sixteen remains open.

**How the proof fits together.** The gap paper gives qualitative structure. The unit-square orbits there force the spectral squared norms into $(2/Q)\mathbb Z$ for a common $Q$. The propagator at that time fixes the counting measure. This gives a pointwise identity that forces many exact distance congruences, which in turn give a small collection of grids covering most of the centers. Averaging the actual Fourier coefficients over a dual lattice tests one such grid. This restricts the large coefficients, first to cover all centers and then to recover their indicator uniformly. Combining families of grids and rounding gives the finite list. These steps avoid the quantitative idempotent theorem proposed in the first plan. The qualitative theorem is still used in the gap paper.

**Decision procedure.** Spectral exclusions on each candidate grid have periodic masks on its dual. Expanding the masks as finite Fourier sums transfers the entire cancellation test to a bounded weighted combination of grids in physical space. Their identical vanishing is a closed finite condition. Test separation by running two searches, one enforcing finite subsets of the physical inequalities and the other enumerating bases of shared dual subgroups. Compactness supplies a negative certificate and any feasible configuration supplies a positive certificate. The finite steps can use [effective quantifier elimination](https://arxiv.org/abs/1409.1534). This is an existence proof of an algorithm. There is no implementation of the general decision procedure here.

## A separate check in one dimension

For a fixed integer $Q\ge1$ assume all frequencies $v$ satisfy $Qv^2/2\in\mathbb Z$. The exact list of possible positive number densities in one dimension at separation $\delta>0$ is
\[
 \left\{k\sqrt{2m/Q}:\quad k,m\in\mathbb Z_{>0},\quad
                    k\delta\le\sqrt{Q/(2m)}\right\}.
\]
Indeed the qualitative result gives a finite union of progressions. They must be commensurate by separation. Take the least positive period $P$, which exists by discreteness of the period group. Write the nonzero frequencies as $j/P$. The indices with nonzero coefficient have gcd one, since a common factor $l>1$ would make $P/l$ a period by Fourier inversion. Their squares have gcd one too, hence $Q/(2P^2)$ is a positive integer $m$. Count $k$ points per period. Conversely, placing $k$ equispaced points per indicated period realizes each density, possibly with smaller least period.

## Exact checks on all 256 motifs

Run here with Python 3 and the standard library.

~~~sh
python -B check.py | diff - check.log
~~~

The [test](check.py) uses period two and all subsets of the eight positions $j/4$ modulo two. For $Q=8$ the possible frequency residues $|v|^2/2\bmod 1$ are $0,1/8,1/2$. For all eight ways of choosing forbidden residues, the test compares actual spectral coefficients with an independent sum of weighted grid translations in physical space. Of 2048 tests, 53 have a nonempty motif and nontrivial mask with total cancellation. The test also checks the least period from the visible frequencies for nonempty motifs and the pointwise identity at all eight positions of every motif. All computations use rational arithmetic in the basis $1,\zeta,\zeta^2,\zeta^3$ for $\zeta=\exp(2\pi i/8)$.

## Points to check in the draft

* In the dense graph argument the selection of a nearby clique can change with the cube size. A fixed grid on a subsequence follows from the qualitative decomposition and bounded independent differences. Only the original incidence constant enters the effective lower bound.
* Every coefficient average uses the restriction of the full counting measure to a grid. No separate nonvanishing of the different summands is assumed.
* The number of families in the uniform approximation is fixed before the precision. This is what permits rounding at all points, including intersections of arbitrarily many period cells.
* Neither test for separation replaces a weak inequality by a strict one. The procedure handles configurations at the prescribed minimum.
