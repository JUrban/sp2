# Sixteen points at a signed axis

[Proof](axis.pdf) · [TeX](axis.tex) · [Exact replay](replay.sh) · [Earlier projection argument](../one/one.pdf) · [Coordinate changes](../halves.pdf)

At a site of the reciprocal Barnes–Wall grid $G$ count $m$ centers at squared distance two and $n$ at squared distance three. All centers are on $G$ with mutual distances at least two. Then $16m+n\le512$ if either

* a symmetry of the grid makes the inner points integral in coordinates centered at the site, or
* no pair involving an inner point within these two shells has squared distance five.

There is no exclusion between outer points. This proves $n\le512$ in every case. The finite estimate on [page 7](axis.pdf#page=7) now costs **102** per unordered pair at squared distance five, against 131072 per center. The previous worst-case charge was 438. The sharp upper density bound follows whenever the number of such pairs per unit volume tends to zero. A general bound on $G$ at the sharp density remains open.

The key count lives in dimension fifteen. On each support given by a nonzero binary linear form taking value one, use the half signs of odd parity. Among all 1920 such vectors at most sixteen have pairwise nonpositive inner products. A strengthened version with two distinguished positions pays an extra unit for certain negative signs. [Counterexamples](counter.py) explain the change of inequalities from the earlier proof.

Run either command here with C++20, Python 3.10 or later and xz.

~~~bash
bash replay.sh
SANITIZE=1 bash replay.sh
~~~

Both the [ordinary](check.cpp) and [weighted](charge.cpp) graph searches use only integers. The [projected verifier](../one/check.cpp) runs with `-DAXIS` and the new [records](witness.xz). The 2086 certificates use a total of 42653 nonzero multipliers. SHA-256 of the decompressed bytes is `7581f46272b7d5d3d26ea0bc6edd0e3489ad14171965259ce0a6b664e4c3010a`. The sanitizer run checks undefined behavior and enables library assertions.

[Optional refit](refit.py) reads the lists of inner points, using NumPy and SciPy to regenerate multipliers. It uses only half of the proved extra charge and does not enter the proof. Other solver versions may find different witnesses.

~~~bash
cd ../one
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B ../axis/refit.py > /tmp/axis16.txt
g++ -std=c++20 -O3 -march=native -DAXIS check.cpp -o /tmp/axis16
/tmp/axis16 < /tmp/axis16.txt
~~~
[A fractional obstruction](../stabilizer/README.md) now shows that even the exact convex hulls for every individual signed axis, with common one-point marginals, can fail in the two-inner case.
