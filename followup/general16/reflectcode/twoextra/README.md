# Two added translates

[Seven-page proof](twoextra.pdf) · [LaTeX](twoextra.tex) · [Rank-five reduction](../rank5/README.md) · [Actual packings](../primal/README.md) · [Numerical search](search/README.md)

Let a full Euclidean lattice $M$ of dimension sixteen carry a surjective binary labeling onto $V=H\oplus\langle b,c\rangle$ where $b,c$ are independent modulo $H$. Delete zero from $H$ and add $b,c$. If the points of $M$ with these labels have separation at least two, their volume per site satisfies the following strict bounds. They are independent of the earlier theorem for lattices. No integrality of squared distances is assumed.

| Order of $H$ | Sites over the labeling kernel | Lower bound | Integers | Check |
|---:|---:|---:|---|---|
| 8 | 9 | 16.1943355213 | [nine](nine.json) | [4,044 boxes](nine.log) |
| 16 or more | 17 or more | 16.7122230612 | [larger](larger.json) | [4,444 boxes](larger.log) |

The two common ingredients are the assignment of shares to companions of a long vector in Lemma 3 and a positive semidefinite kernel indexed by binary labels in Lemma 4. At order 16 and above the same matrices work unchanged at every order, and the Fourier conditions reduce to testing endpoints and slopes. Corollary 2 also applies to codes of other shapes by mapping the actual short labels.

Using the [lattice result](../../../solo16/single/README.md) and [five-site result](../README.md), Corollary 7 leaves only six affinely independent labels in binary rank five. There is no general optimality claim for arbitrary packings or even for all reflection-symmetric packings.

## Reproduction

In this directory with NumPy and python-flint installed, run the following with assertions enabled.

~~~sh
python -B check.py nine.json
python -B check.py larger.json
python -B labels.py
~~~

[rad.py](rad.py) reconstructs the rational matrix constraints, diagonal, tail, ratio and Fourier tests. [check.py](check.py) certifies the remaining continuum of parameters with integer upper bounds on Bernstein coefficients. These use [core.py](../core.py), [count.py](../count.py) and [verify.py](../verify.py) in the parent directory. The ratio uses a rational lower bound on $\pi$. The last command gives an additional [check](labels.log) on four orders of the group by explicit labels, characters, kernel identities and maximal compatible charges. The proof in the paper handles all orders.

Pass a further argument `--full` to either of the first two commands to check even the boxes equivalent by symmetry. The [nine-site check](nine-full.log) and [larger check](larger-full.log) then cover 7,496 and 8,133 boxes. To split work, after the filename pass one or more test indices between 0 and 18. This checks only those pair or cycle constraints. When splitting, also run the corresponding scalar and matrix checks separately with the commands below.

~~~sh
python -B rad.py nine.json
python -B rad.py larger.json
~~~

Both [searches](search/README.md) reproduced the final integers from the stored sampling locations in fresh directories here. The exact verifiers use no optimizer or sampling logs.
