# Rounding near contacts

[Seven-page draft](round.pdf) · [LaTeX](round.tex) · [Plan](plan.md) · [First argument](balance.md) · [Research map](../map.pdf)

Consider any unit ball packing in dimension sixteen. Select 4320 neighbors of one site. Suppose their squared distances from the site belong to $[4,4+\epsilon]$ and the mutual inner products of their vectors from it are within $\epsilon$ of integers.

* For $\epsilon\le10^{-5}$, rounding the Gram matrix to the nearest integers gives an actual integral contact star in dimension sixteen. It is an antipodal spherical 7-design. One can place it with each vector moving by at most $7\epsilon$. Every additional site is farther than 2.07 from the central site.
* With 4319 selected neighbors the same rounding and displacement conclusions hold for $\epsilon\le5\cdot10^{-6}$. The missing opposite completes the design. At most one other neighbor can be within distance 2.04. Such a neighbor at distance $d$ is within $4(d-2)+40\epsilon$ of the predicted missing position. No arithmetic condition on extra sites is needed.

The key is to rule out an extra dimension, even if the rounded matrix has negative eigenvalues. Balancing at most seventeen signed columns in its row space gives a short sum. Subtraction reduces its formal squared length, until an inequality on 24 projections contradicts the choice of functional. The proof uses the spherical harmonic addition formula. It does not need the classification of integral stars.

The [rational check](check.py) uses the Python standard library. Run with assertions enabled and compare to [the log](check.log).

~~~sh
python3 -B check.py
~~~

This is a research proof for checking. The code checks numerical steps. [The subset theorem](missing/README.md) applies this to density and exact completion. It still requires a mechanism for obtaining good stars or charging for their absence.
## A partial spectrum

[The rigidity theorem](rigid/README.md) detects local rigidity of any nearly balanced configuration of unit directions, using only the inner products above a threshold. In particular it excludes the proposed three-point data from any actual distribution of contact configurations. A finite list of short distances can in this way force atomic mass at long distances.
