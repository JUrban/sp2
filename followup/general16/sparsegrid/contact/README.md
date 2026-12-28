# Using contact triangles to bound occupation of the reciprocal grid

[Paper](contact.pdf) · [TeX](contact.tex) · [Permutation verification](check.cc) · [Coordinate verification](replay.py)

Let $L$ be Barnes–Wall of minimum length two. An arbitrary packing of unit balls whose centers lie on $G=L^*$ has upper density at most
\[
  \frac{10625400991597467278733789662464}{10143096248498186739091921673869}
         \frac{\pi^8}{16\cdot8!}
      < 1.047551\frac{\pi^8}{16\cdot8!}.
\]
It suffices for each center to be within $W<(2-\sqrt3)/2$ of the same isometric copy of $G$. No period assumption is needed. The construction $L$ gives a factor one. The gap to one and the restriction on the centers remain.

The [previous calculation](../mean/README.md) used the second moments of the two short neighbor counts around a vacant site. Adding positive semidefinite constraints on triangles at an **occupied** site makes a large difference. We express both tests using the same translation-invariant three-point probabilities. See the [notebook](../../NOTEBOOK.md) for the numerical test that motivated these constraints.

## Reproduction

Keep the adjacent [mean](../mean/) directory in place. In this directory on 64-bit Linux with GCC, GMP development files, Python, NumPy, SciPy and python-flint, run

```sh
g++ -std=c++20 -O3 check.cc -lgmpxx -lgmp -o /tmp/contact16
/tmp/contact16
python -B replay.py
```

The [short-shell input](certificate.txt) contains two variance rows and 551 squares. The contact calculation takes the [cell representatives and translation links](cells.txt) and [61 additional rows](squares.txt). Compare [check.log](check.log) and [cross.log](cross.log). The integer fraction is the same. Decimal printing may differ at the last digit.
