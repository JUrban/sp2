# An integral subset at mixed denominators

[Seven-page draft](integral.pdf) · [Source](integral.tex) · [Initial plan](plan.md)

On half an even unimodular lattice in dimension 16, take a packing of separation two with one sign throughout for $\sin(\pi d/2)$, where $d$ is squared distance. Assume its mass, 256 times number density on a sequence of expanding balls, is greater than 15.6. A single real point outside one eighth of the lattice that sees only one weak sign on this packing forces every squared distance inside the packing to be integral. Even its sign may be different. The mass at sites having even squared distance to all the others is greater than 14.4 on a lattice with root system $D_8^2,D_4^4$ or $A_1^{16}$.

In particular for the [mixed problem](../row/row.pdf) at total mass above 15.999, the large row on which we obtained half-integral squared distances now has **integral** squared distances. A single site outside this row is enough. Its limiting frequency can be zero. The bound for the full mixed problem is still open here.

## Checks

Run both with a standard Python 3 interpreter and assertions enabled.

~~~sh
python3 -ISB torow.py | diff -u torow.log -
python3 -ISB repeat.py | diff -u repeat.log -
~~~

* [First calculation](torow.py) and [log](torow.log). Use fixed-point price sums, padded lists and 4383 terminal boxes in rotating and aligned mass.
* [Second calculation](repeat.py) and [log](repeat.log). Use rational recursion for variable lengths, sorted word probabilities and 5453 terminal boxes in total exterior and aligned mass.
* Both adapt the corresponding [half-integral checks](../../../half/cover/README.md). Every count of available residues scales by two thirds, while costs from missing sites use the actual masses. The full comparison includes 1962 parameter and flag choices before pruning, 3149 rotating cases and 49 remaining aligned triples.

The arithmetic checks leave mathematical reductions to be reviewed. See the [earlier row theorem](../row/README.md) for additional dependencies.
