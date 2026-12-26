# Independent audit of the exceptional three-point test

I reviewed [the proof](../../lead/line/triple.md) and [the C++17 checker](../../lead/line/triple.cpp) and found no gap. The source SHA-256 at review was `5e0f9a90aa8be3d87e2ec70aba4e16b742db2fbdc9de57512b7a7dbcde9e481f`. I rebuilt it with `c++ -std=c++17 -O3 -ftrapv` and ran it on one core. The fresh output matches [the checked-in log](../../lead/line/triple.log) byte for byte.

## Mathematical checks

For the averaged bound $B_i\le11/9$, in a single coordinate the sum of the three shifted squared distances is convex on every interval between consecutive antipodes and equals $11/9$ at either endpoint. Average over the shifts after summing the three coordinates. Thus a violation needs $S>16/3$. The choice of a shift for each row must be the same across all three coordinates of that row. Enumerating all base-three representations of integers 0 through 26 and testing the same index on the three factors does exactly that. Each of the 27 expressions strictly exceeds nine at a counterexample, because their minimum does.

The six paths through a cube cover it by sorting fractional parts in nonincreasing order. A difference of two entries stays in a closed interval between two consecutive multiples of $1/3$, as does each shifted entry. No distance has a kink interior to such an interval. Each cost is therefore convex on the tetrahedron. This remains true under bisection. The three pair distances of one coordinate sum to at most two, by the three arcs between its cyclically consecutive points. Since $f(t)\le t$, a tetrahedron contributing at most $4/3$ everywhere cannot be in a counterexample. Permuting the three coordinate factors leaves all 31 tests invariant.

## Program checks

* In units $M=2D^2$ the values $d(d+D)$ and $2d^2$ implement $f(d/D)$ and $(d/D)^2$ exactly. The modular argument after adding $8D$ is nonnegative, the shift step is $2D/3$, and every threshold is integral. Entries 28 through 30 are the three pairs in cyclic order.
* The search builds all $6^3\cdot 6$ tetrahedra, retaining 864. The three nested nondecreasing indices represent $864\cdot865\cdot866/6=107868960$ root products. No `cells` pointer is taken until after all vector appends.
* After appending a test in `play`, let $F_k(h)$ be the sum over selected tests on vertex $h$ of factor $k$. The invariant is $v[k][h]=F_k(h)-\max F_k$ and $\texttt{accum}=\sum_k\max F_k-\sum C$. Indeed adding a new vertex value before normalization makes the temporary maximum the change in that factor's maximum. Summing these changes updates the second expression exactly. Thus success requires an upper bound at most zero on a sum of strictly positive margins. The choice of next test and the early failure branch can only affect the amount of further work.
* The two midpoint replacements cover the parent by splitting according to the order of the barycentric weights of the chosen endpoints. The program checks divisibility before taking the midpoint. Both replacements use the saved original tetrahedron. Each stack-local child is alive throughout the recursion using its pointer, which is overwritten before the next recursive read.
* The stated bound $50\cdot27M<2^{21}$ covers cumulative margins, normalized vertex values and intermediate increments. The two comparison sentinels are outside this range and inside signed 32-bit range. Edge squared lengths are at most $3(2D)^2$, and statistics fit their declared ranges on the checked run.

The replay counted 3,296 binary splits, depth at most two, and 107,872,256 certified leaves. This agrees with the number of roots plus the number of splits. Thus the strict hypotheses and the non-strict conclusion are implemented with the correct endpoint conventions.
