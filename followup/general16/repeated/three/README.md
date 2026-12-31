# A sharp bound allowing thirds and a uniform gap

[Four-page theorem](ternary.pdf) · [Five-page proof on the grids](thirds.pdf) · [Source](ternary.tex) · [Grid source](thirds.tex)

Pack unit balls in dimension sixteen. Write $w=3s/2$ for each squared separation $s$ between centers. Assume $w$ is always integral, and use **one** of the following rules throughout the packing.

| Permitted values of $w$ modulo six | First permitted squared separations |
| --- | --- |
| 0, 3, 4, 5 | $4,6,20/3,22/3,8,10,32/3,34/3,12,\ldots$ |
| 0, 3, 1, 2 | $4,14/3,16/3,6,8,26/3,28/3,10,\ldots$ |

The sharp upper density is $\pi^8/(16\cdot8!)$. In fact, above $4095/4096$ of this value, **all** squared distances are even and all centers lie in a translate of an even unimodular lattice. Even one fractional squared separation forces the stated gap. There is no assumption on a period, grid, number of sites or rank.

The first row is the part of the [complementary bands](../README.md) consisting of multiples of $2/3$. The [single odd residue theorem](../odd/integer/README.md) handles the integer part of the same bands. Neither result allows both lists together. Real distances in the bands and the general sphere packing problem remain open.

## Why the low-occupancy classes matter

The [earlier index argument](../index/index.pdf) uses two matrices of complex phases. Here the imaginary part of one matrix is a fixed multiple of the matrix detecting noneven squared distances. Its norm gives an upper bound on the **second moment** of the mass in incompatible classes as seen from each site. A large compatible set lies in an even lattice. Any site outside it is compatible with at most a single layer out of three. Rounding the occupancy bound for the whole lattice and for that layer often forces more second moment than the norm permits.

* [All denominators in this ternary rule](ternary.pdf). The two tests eliminate 275 of the 287 parameter pairs that require inspection. Six more are ruled out by counting root components, including a bound of eight mutually nonpositive roots in $D_5$. Six cases go to the grids.
* [The two grids](thirds.pdf). The layer compatible with an outside site receives unpaired root steps from the other two layers, because a reflection would exchange the two residue classes while preserving parity. Combining that count with the second moment gives the gap.
* The root-count input is [Lemma 2 of the integer-distance argument](../odd/integer/integer.pdf). Its proof allows either the modular Fourier pair or a degree-57 Gaussian certificate. The tables of root systems use [Section 2.3 of Heimendahl et al.](https://arxiv.org/pdf/2105.07868#page=6).

## Checks

[Early plan](plan.md) · [Grid argument](unimodular.md) · [General case](general.md)

~~~sh
python -ISB check.py | diff -u check.log -
python -ISB reduce.py | diff -u reduce.log -
python -ISB independent.py | diff -u independent.log -
~~~

The [grid checks](check.py) count root characters in each lattice, enumerate small root systems, compute an orthogonality bound inside $E_6$ and verify the cubic comparison. The [reduction checks](reduce.py) cover all determinant cases, bound the root counts and solve the small $D_5$ problem directly. A [separate reduction](independent.py) keeps the original units of the phase inequality, uses dyadic enclosures, and enumerates by the dual index. Both analytic proofs need independent review, especially the operator norm scaling, the affine layers and the change to a larger grid.
