# Four shells on the reciprocal Barnes–Wall grid

[Proof](five.pdf) · [TeX](five.tex) · [Integer check](check.cc) · [Output](check.log)
**[Improvement on the full grid](../marked/README.md)** to a factor below 1.029653 by adding two marked contact tests.


Let $L$ be Barnes–Wall of minimum length two. For a packing of unit balls with centers on $G=L^*$ the upper density is at most
\[
  \frac{159077808504477300040070301872}{154004028830208051146757721859}
           \frac{\pi^8}{16\cdot8!}
    <1.032946\frac{\pi^8}{16\cdot8!}.
\]
It suffices for all centers to be within $W<(2-\sqrt3)/2$ of the same isometric copy of $G$. No period or pattern of occupation is assumed. The construction $L$ gives a factor one. The restriction on the positions of the centers remains necessary in this argument.

The [vacancy argument](../mean/README.md) and [contact test](../contact/README.md) used the first three shells. Here we retain all four shells through squared length five and use both the vacant and occupied states of the origin on this larger set of sites. Each gives a positive semidefinite matrix, and they involve the same unknown probabilities. There are 314 direct links to short-shell triples and 499 checked pair translations in [the partition input](cells.txt). The [integer rows](certificate.txt) specify 551 local, 179 occupied and 202 vacant squares.

## Reproduction

Keep the adjacent [mean](../mean/) directory in place. In this directory on 64-bit Linux with GCC and GMP development files, run

```sh
g++ -std=c++20 -O3 check.cc -lgmpxx -lgmp -o /tmp/five16
/tmp/five16
```

A separate [coordinate calculation](replay.py) needs Python with NumPy, SciPy and python-flint. Run `python -B replay.py` in this directory. The [full coordinate check](cross.log) obtained the same exact fraction.

Both tests take only the three text inputs here and in the adjacent directory. The precise files used for the calculation have these SHA-256 digests.

```
8729b69d6bafcbd928762e42cd66331920c342965d14f19f9621c18dcfee7218  certificate.txt
57b40162ab4228ca9a34a296447f4edec1825d1e0a537fa524242729d168065b  cells.txt
24b744d0172ba7243a01ca532d628ced1cc9eaaedfbd60825f8c11b294b19678  ../mean/trees.txt
```
