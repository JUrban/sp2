# All odd denominators without a grid hypothesis

[Four-page reduction](odd.pdf) · [LaTeX](odd.tex) · [Seven-page grid proof](../oddorder/roots.pdf) · [Proof guide for the grids](../oddorder/README.md)

Consider arbitrary unit balls in dimension sixteen. Suppose that for one odd positive integer $q$, half the squared distance between any two centers is a multiple of $1/q$. Impose one of the following rules throughout.

* The squared distances belong to $\{4\}\cup[6,8]\cup[10,12]\cup[14,16]\cup\cdots$.
* They belong to $[4,6]\cup[8,10]\cup[12,14]\cup\cdots$.

The draft proves the sharp upper density $\pi^8/(16\cdot8!)$. A single squared distance that is not even forces upper density at most $4095/4096$ of that value. Above this threshold all sites lie in one translate of an even unimodular lattice. This covers upper uniform number density with no periodicity, no prior grid and no limit on the size of the common odd denominator. It leaves even denominators in general and unrestricted sphere packing open.

## Why the reduction works

Choose a maximal compatible subgroup containing the classes that each have more than a certain occupied fraction. Its preimage is an even lattice $L$. Two bounds meet outside $L$.

* On one fixed parity the two Fourier phase matrices have the same norm bound in the space of labels. This bounds the mass per parity.
* All sites incompatible with one label must use an affine space of parities restricted by the sites on the label. Sum over labels with a weight proportional to their mass. This bounds the number of parities outside $L$.

The [rounded occupancy lemma](../odd/integer/integer.pdf) also bounds the mass compatible with any one exterior site by passing to a lattice of odd index at least three. Out of 199 initial determinants, two rounds of these estimates leave sixteen. In eleven cases the allowed root systems have too few roots or their root lattices have impossible determinants. The five powers of four lead back to the grids.

## Arithmetic checks

Run these with standard Python and assertions enabled.

~~~sh
python -ISB table.py | diff -u table.log -
python -ISB verify.py | diff -u verify.log -
~~~

The second check uses occupancy intervals instead of iterated inequalities, loops over all residual odd orders dividing the determinant, and uses dynamic programming for the root determinants. See [the working notes](plan.md) for the initial parity argument. The proofs, including dependencies, are research drafts subject to independent review.
