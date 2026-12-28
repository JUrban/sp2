# Arbitrary occupation of the reciprocal Barnes–Wall grid

[Proof](mean.pdf) · [TeX](mean.tex) · [Integer input](certificate.txt) · [Group data](trees.txt)

Let $L$ be Barnes–Wall of minimum length two, $G=L^*$. For **any** subset of $G$ at separation two, the upper packing density is at most
\[
  \frac{1406561506411201270389824950016}{1268193230933475905483428368911}
          \frac{\pi^8}{16\cdot8!}
      < 1.109107\frac{\pi^8}{16\cdot8!}.
\]
This covers arbitrary periods, nonperiodic choices and packings of points each within distance $W<(2-\sqrt3)/2$ of the same isometric copy of $G$. The [two-point Fourier obstruction](../four/README.md) rules out a factor below $623/548$ by absolutely summable scalar tests. The desired factor one remains open for the full grid problem here. The restriction on the positions of the centers is essential to the proof.

## Reproduction

In this directory with a 64-bit Linux system, GCC, GMP development files, Python, NumPy, SciPy and python-flint, run

```sh
g++ -std=c++20 -O3 check.cc -lgmpxx -lgmp -o /tmp/mean16
/tmp/mean16 trees.txt < certificate.txt
python -B cross.py
```

The [permutation check](check.cc) and [coordinate check](cross.py) independently recompute the integer fraction. See their [first log](check.log) and [second log](cross.log). The input uses only the variance term and 551 ordinary three-site squares, tagged by mode 3. No solver is needed.

The [local counterexamples](../mixed/README.md) explain why a fixed pointwise inequality fails. We use a variance test on the numbers of neighbors of a vacant site. Triples in that neighborhood also occur around other sites. Identifying their translates, together with the positivity of conditional second moments, strengthens the variance test.
