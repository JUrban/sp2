# Binary lifts at unbounded exponents

**[All levels simultaneously, including the endpoints](graph/README.md)** · [Graph theorem](graph/allpairs.pdf)

[Five-page paper](lift.pdf) · [LaTeX](lift.tex) · [Plan](plan.md) · [Plane test](plane.py) and [output](plane.log)

For an even quadratic lattice $U$ of odd determinant impose one weak sign of $\sin(\pi d/2)$ on all squared distances $d$ on the scaled grid $2^{-j/2} U$. For each label $A$ modulo $2U$ count the occupied prefixes $S_A$ modulo $2^j U$, before scaling. Two labels conflict if their difference has odd half norm before scaling.

If $A,C$ conflict then $S_A S_C\le m^2 2^{(j-1)D}$ in dimension $D$, **uniformly in $j$**, where $m=1$ for odd $j$ and $2$ for even $j$. For odd $j$ this gives the product bound sought in the initial plan. At even $j$ a single middle bit can enter every internal test. Separating by this bit gives the factor two on each side.

The proof projects onto a cyclic group separately for each direction of low digits. Every branch in the low digits forces a bit of the high projection. The tree count and character orthogonality pay for all directions together. In dimension sixteen the normalized conflict matrix has operator norm at most $3m/(4\sqrt{\det U})$, independently of the exponent. The graph at this point counts only the top binary conflicts.

The plane test searches for violations of the stronger product bound with $m=1$ on both binary planes. Use Python with NumPy. Each line contains exponent, form, least odd cross value after choosing orientation, candidates per side, search nodes, largest product actually visited, target and status. Pruning uses only the target. The visited maximum is generally **not** an estimate of the actual maximum. No part of the proof relies on the test.

~~~sh
for j in 3 4 5; do python plane.py "$j" --limit 0; done | diff -u plane.log -
~~~
