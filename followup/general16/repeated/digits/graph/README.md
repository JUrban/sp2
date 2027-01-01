# One operator bound on all non-even pairs

**[Arbitrary denominators and irrational offsets](mixed.md)** · [Proof](four.pdf)

[Nine-page draft](allpairs.pdf) · [LaTeX](allpairs.tex) · [Development](plan.md) · [Arithmetic and small tests](verify.py) · [Output](verify.log)

Let the sites in dimension sixteen have squared distances $d$ with $2^j d$ integral for a single integer $j\ge0$. Require either $\sin(\pi d/2)\le0$ on all pairs or the reverse inequality on all pairs. Form the graph connecting two sites exactly when $d$ is **not even**. The graph includes every binary scale. It can have edges arbitrarily close to endpoints of the allowed intervals.

* The adjacency matrix on a ball of volume $V$ has operator norm at most $(2\sqrt2+o(1))V/256$, uniformly over the location of the ball. The constant improves to $2$ on any grid $2^{-t/2} U$ with $U$ even unimodular.
* Write $F$ for 256 times upper uniform number density. At $F\ge16$, at most a fraction $\sqrt2/8$ of ordered pairs are edges in the limit along balls realizing $F$. This becomes one eighth on the indicated grids.
* At $F\ge16$ there is an actual subset of mass above $F-0.592$ where **every** squared distance lies in $2^{-64}\mathbb Z$. On the grids the loss is less than $0.274$. The exponent is absolute, though still far too large to use the [quarter theorem](../../fourth/all/README.md).
* All estimates allow sets of arbitrary minimum distance. The conclusions use the common sign assumption. This does not yet prove the sharp bound under that assumption or in the unrestricted problem.

The finite argument first counts projections of one side of a line. If the two lifts of a projection occur, the endpoint rule can force the entire opposite side into a single residue per label. This gives an elementary induction even with an arbitrary background phase depending on the two colored labels. Lines of all orders partition the required pairs. Summing their energies uses each nonzero character once per label. Inactive projections can cancel in the character sums, while active ones cannot have opposites.

This resolves the geometric aim of the [earlier scalar Fourier experiment](../../wave/README.md) with a different operator, using the sign rule on the actual set. The Fourier experiment's scalar majorant question stays open.

The proof is independent of the [single-level count](../README.md) and of computer calculations. Run the exact constant checks and small finite tests with Python 3.

~~~sh
python3 -ISB verify.py | diff -u verify.log -
~~~
