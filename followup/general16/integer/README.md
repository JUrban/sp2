# Both odd residues in dimension sixteen

**[A sharp Fourier theorem on two dual D8 grids](sections/twolayer/lift/deeper/README.md)** · [Seven-page draft](sections/twolayer/lift/deeper/twocopies.pdf). Every subset of $(D_8^*)^2$ of minimum distance two has centre density at most $1/16$, sharp. This covers nonperiodic sets and both odd residues. There is a quantitative charge for missing periods, with two exact checks. The smaller Fourier family has a certified strict obstruction.

**[A periodic obstruction to the individual row bound](sections/odd/excessrow.pdf)** · [Symmetric variant](sections/odd/symmetry.md). With both odd residues the needed score can be exceeded by nearly one eighth even on two scaled copies of $E_8$. This happens at an occupied row. The example has low overall density and leaves the averaged test open.

**[A sharp row test without periods](sections/odd/README.md)** · [Proof](sections/odd/rows16.pdf). At each occupied vertical row count its horizontal positions and those of its unit-step neighbors. Certain shifted parity patterns, sets of up to eight neighboring residues, or a common local unscaled $E_8$ grid suffice. Vertical squared distances must be integers. These tests can differ between rows.

**[A sharp bound for horizontal periods through index four](sections/torus/README.md)** · [Proof](sections/torus/smallperiods.pdf). The horizontal coordinates are on $E_8/\sqrt2$, periods contain $\sqrt2 J$ where $J$ has index at most four in $E_8$, and projected squared distances on the other factor are integers. No vertical periods needed. Fifteen exact kernels cover 46,715 index-three and index-four subgroups.

**[A sharp weighted density estimate in dimension eight](sections/roots/README.md)** · [Proof](sections/roots/weighted8.pdf). For integer squared distances, weight at the center plus a sixteenth of the weight at unit distance controls the density. A sharp quantitative threshold forces a single scaled $E_8$ grid. The underlying rank-eight determinant inequality has two exact checks. This allows projected counts at occupied positions alone.

**[Finite-range two-sheet theorem](sections/local/README.md)** · [Proof](sections/local/patch8.pdf). Under either of the eight-dimensional period conditions below, test projected distances only through 320. An explicit error bound allows exceptional regions. No common grid is required for distant pieces.

**[A sharp bound with eight periods](sections/README.md)** · [Proof](sections/projected8.pdf). Either index-two period subgroup of $\sqrt2 E_8$ on one factor suffices if squared distances on the complementary projection are integers. The other coordinates can be arbitrary real numbers. A projected multiset with no three occurrences mutually within one has density at most two under the integer condition, with a two-sheet classification of periodic equality. The earlier [vacancy and anchor tests](outer/README.md) concern the two scaled $E_8$ grids without this period hypothesis.

**[A touching pair with 296 common contacts](edge/README.md)** · [Five-page proof](edge/edge296.pdf) · Sharp for every norm-four orbit on both even unimodular grids. Exactly one orbit allows 296. The other four have maximum 280. This rules out a proposed pointwise step in the [mixed-parity test](cube/plan.md).

**[Local equality on a ball](stability/twoblock.pdf)** · [Source](stability/twoblock.tex) · [Integer check](stability/characters.py). A ball of radius at least $4+\sqrt3$ with every count tight agrees with a unique periodic optimum on this grid. All squared distances there are even. The proof needs 120 character comparisons in addition to the transfer below. Run the new check with `python3 -ISB stability/characters.py`.

**[Sharp bound on a grid with polar rank two](neighbor/neighbor.pdf)** · [Source](neighbor/neighbor.tex) · [Transfer script](neighbor/transfer.py) · [Charge counts](neighbor/counts.py) · [Log](neighbor/transfer.log)

Let $D=D_8$ and let $K$ consist of $D\oplus D$ and its translate by the all-halves vector. Every packing with centers in $K^*$ has number density at most $1/16$ for minimum distance two. This includes arbitrary subsets, with no restriction on the odd squared distances modulo four. Nonlattices attain the bound. Periodic equality forces all vectors of $2D\oplus 2D$ to be periods.

The proof counts at all ambient sites, moving a contribution of each of certain pairs from two sites to fourteen others. A word argument bounds the new charge. This grid has **one specific** rank-two form for $2x\cdot y\bmod 2$ and root system in its radical. Higher polar ranks and other grids remain to be handled. The [original plan](plan.md) explains why all integer squared distances would be a useful more general theorem. The [earlier word lemma](../sparsegrid/transfer/words/words.pdf) is included in the new paper for convenience.

Run with Python 3.10 or later using assertions. No inputs outside this directory or third-party packages are needed.

~~~sh
python3 neighbor/counts.py
python3 neighbor/transfer.py
python3 torus/exact.py
~~~

The last command checks a separate [limitation on two larger grids](torus/README.md). These are research drafts and calculations for independent review.
