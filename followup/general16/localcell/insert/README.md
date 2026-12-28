# The sharp insertion radius

[Five-page paper](insert.pdf) · [LaTeX](insert.tex) · [Plan](plan.md) · [The example](../localcell.pdf)

In an arbitrary unit-ball packing, suppose that the first two Barnes–Wall shells occur at a site. Every further site is at distance **at least $1+\sqrt3$** from it. All 61,440 positions at equality have been determined, and they fit simultaneously. The original lattice Voronoi cell of volume sixteen avoids all the other open unit balls. Its actual Voronoi cell in the packing could be smaller. No claim about the simultaneous use of the original cells at two centers is needed here.

## Proof checks

Use Python 3.10 or later with assertions enabled. Both checks use just the standard library. Run from this directory. The second check additionally imports [the original coordinate lists](../coords.py).

~~~sh
python -B check.py
python -B audit.py
~~~

* [check.py](check.py) · [output](check.log) · Reads the [303 products](products.jsonl). Each factor is classified by squared norm and congruences or by the order of the coordinates. Checks all coefficients by orbit sums in groups of order 96 and 8.
* [audit.py](audit.py) · [output](audit.log) · Rotates the two shells in the original coordinates and chooses signs representing each of ten syndromes. Expands every group element explicitly. All 18,968 products have valid factors. Checks the ten homogenized quadratic identities by evaluating on the 17 coordinate vectors and their 136 pair sums. These values determine every coefficient by subtraction.
* [find.py](find.py) · [output](find.log) · Optional search and reconstruction with NumPy, SciPy and SymPy. Run in a scratch directory to generate a new copy of the certificate. Different numerical pivots may give different identities. Verification is exact and independent of the search.

Review the change of frame, the reduction by sign syndrome, and the argument that the last half-unit positions form an affine hyperplane. This is a research proof draft.
