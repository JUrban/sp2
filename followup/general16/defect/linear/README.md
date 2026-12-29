# A linear cost for exceptional pairs

[Proof in nine pages](linear.pdf) · [LaTeX source](linear.tex) · [Earlier removal theorem](../../removal/README.md) · [Arithmetic audit](check.py) · [Initial plan](plan.md)

## Finite configurations

Take any $n>0$ sites in a ball of radius $R$ in dimension sixteen, separated by at least two. Let $m$ count the **ordered** pairs at squared distance farther than $\epsilon_0$ from the even integers. For absolute positive constants we obtain
$$
16n\le\operatorname{vol}(B_{R+b})+C m/n .
$$
Thus the error per site is linear in the fraction of failures. In particular for sequences with $R\to\infty$ and $m=o(n^2)$ the upper number density is at most $1/16$, sharply. There is no assumption on coordinates, period, number of contacts or the way failures are distributed. Density alone has yet to supply the pair condition.

## Why linear?

Delete sites with high exceptional degree, at cost $O(m/n)$. If a large dense configuration remains, a single rigid motion fits it to the dual of an even lattice with errors of order $\epsilon_0/R$. The repeated differences and the paths used to round their products work in every dimension. The lattice contains a majority of the labels. Every label has even squared distance to all members of this lattice. Between labels outside that majority there can still be violations. The estimate charges in full for both kinds of site, by a Fourier sum over the lattice and the elementary bound on the size of an obtuse set. This last step uses [the Fourier pair, Theorem 3](../../../solo16/modular.pdf).

For Barnes–Wall itself the sum is constant. Thus an arbitrary packing in the part of its dual consisting of vectors of even squared norm already has the sharp bound. No occupancy condition is then needed.

## Constants and limitations

Run `python -ISB check.py | diff -u check.log -` in this directory. The script audits parameter inequalities on sample inputs including the required $d=16$ and $\nu=1/256$. The proof is mathematical. In the stated parameters $10^{-6244}<\epsilon_0<10^{-6243}$, $10^{184}<C<10^{185}$ and $10^{186}<b<10^{187}$. These are very conservative. The earlier square-root estimate permits a different and substantially wider test. It allows all residues in $[0,2]$ modulo four plus a fixed tolerance. Obtaining the present linear conclusion for such a test would still need a new argument.
