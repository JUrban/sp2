# Tests at unbounded powers of two

[Self-contained five-page paper](binary.pdf) · [LaTeX](binary.tex) · [Arithmetic](table.py) · [Output](table.log)

Suppose $U$ is any integral lattice of odd determinant $N$ in dimension sixteen. Take an arbitrary set in a translate of $2^{-n/2}U$ with one weak sign of $\sin(\pi |x-y|^2/2)$ on all pairs. Let $d$ be the affine dimension of the occupied residues modulo $2U$ after rescaling. The upper uniform number density satisfies $\rho\sqrt N<3/50$ for these ranges.

| $d$ | $n$ for even $U$ | $n$ for odd $U$ |
|---|---|---|
| 16 | at least 3 | at least 3 |
| 15 | at least 4 | at least 4 |
| 14 | at least 5 | at least 6 |
| 13 | at least 9 | at least 10 |

For $d=16$ and $U$ even the stronger bound is $\rho\sqrt N<53/1000$. No periodicity or minimum separation is needed. The bound is strict because these hypotheses include many genuinely occupied binary directions. Barnes–Wall itself cannot satisfy them at separation two. A grid containment without the rank condition does not give the result.

The proof first applies two Fourier matrices from the [index method](../README.md). A label with more than a thirty-second of its capacity occupied can have only four independent binary conflicts. At most 288 binary residues can support such labels. At each binary residue drop a test point from an affine basis, retaining independent distance tests. Their possible values with few nonzero entries can be counted uniformly in $n$. An odd lattice loses at most one bit in the first lift.

Run from this directory with Python 3 and assertions enabled.

~~~sh
python3 -ISB table.py | diff -u table.log -
~~~

The calculation only checks rational constants. The analytic argument is a draft for mathematical review. Lower binary dimensions, unequal invariant factors in the lattice of differences and the sign condition still matter.
