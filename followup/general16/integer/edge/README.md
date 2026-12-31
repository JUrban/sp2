# Common neighbors of a touching pair

[Five-page proof](edge296.pdf) · [LaTeX](edge296.tex) · [Constructions](example.py) · [Checks](example.log)

Fix two points at distance two in a sixteen-dimensional even unimodular lattice. How many other points of that lattice can be chosen at distance two from both, with all chosen points mutually separated by at least two? This is a question about a single pair in a packing. The rest of the lattice may be vacant.

* Both types of edge in $E_8\oplus E_8$ have sharp maximum **280**.
* In $D_{16}^+$ a displacement of four signed ones permits **296**. The other two types have maximum 280. The extra sixteen come from the comparison with length-twelve binary codes. The proof uses the published bound [A(12,4) = 144](https://aeb.win.tue.nl/codes/binary-1.html) and an explicit instance of [Julin's construction](https://neilsloane.com/doc/Me185.pdf#page=8).
* The bound of 296 also applies within either maximal half-step grid from a doubly even self-dual binary code when all squared distances among these neighbors are even. No condition on other sites is needed. The 296-neighbor example occurs in both grids with periods twice the coordinate units, and every squared distance in the example is even.

The [mean-degree result](../../mean280/README.md) for such even configurations is consistent with all of these counts. There is a genuine excess at an individual edge, so a transfer argument needs to use other edges or neighboring sites. In the [three-shell count](../cube/plan.md) the proposed weight of 512 can reach 528 just from two unit neighbors and the common contacts.

For a reproducible check of all five examples, run the following command using Python 3 and the standard library with assertions enabled.

~~~sh
python -ISB example.py | diff -u example.log -
~~~

The upper bounds are proved in the draft. The local script does not check the classification of even unimodular lattices or the external length-twelve upper bound.
