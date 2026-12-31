# Pair relaxation on two finite grids

[Integer checker](exact.py) · [Witnesses](pairs.json) · [Output](exact.log)

For $U=E_8\oplus E_8$ or $D_{16}^+$ take the finite quotient $U/4U$ of order $2^{32}$. On scaling by $1/\sqrt2$, minimum separation two means that nonzero differences of minimum squared norm below eight in the original coordinates are forbidden. The number of points corresponding to Barnes–Wall density is $2^{20}$. The usual finite Delsarte linear program has optimum divided by $2^{20}$ as follows.

| $U$ | Exact ratio | Approximate |
|---|---|---|
| $E_8\oplus E_8$ | $10848918848/9017250953$ | 1.2031 |
| $D_{16}^+$ | $83792392/70164729$ | 1.1942 |

These are optima of relaxations. No packing above Barnes–Wall is constructed. For the unnormalized Fourier transform $F$ with characters $i^{x\cdot y}$, the checker verifies a function $f$ with $Ff\ge0$, with $f\le0$ at allowed nonzero differences and with positive values $f(0),(Ff)(0)$. Every normalized nonnegative autocorrelation $a$ with $a(0)=1,Fa\ge0$ vanishing on forbidden differences then satisfies $\sum a\le 2^{32}f(0)/(Ff)(0)$ by summing $af$ in both domains. For a packing the sum is its cardinality. A second integer vector $p$ gives $a=Fp/(Fp)(0)$ meeting this bound. This proves sharpness for the LP even without imposing symmetry. Repeating $a$ periodically on $U$ gives a nonnegative positive definite sequence with the corresponding forbidden zeros and mean, so merely freeing the period does not evade this obstruction for pair tests.

## How the integer transforms are computed

* For $E_8$ generate simple reflections in the simple root basis modulo four. The code counts $1,240,2160,6720$ residues with representatives at squared norms $0,2,4,6$ respectively. These are all the short residues. Indeed direct enumeration in the integer and half-integer description gives those shell sizes, and the short vectors inject since $2\sqrt6<4\sqrt2$. Take unordered pairs of orbits and the product transform, adding the swapped column when the two factors differ.
* For $D_{16}^+$ write a vector as $n+s\mathbf1/2$ with integer entries of $n$ summing to an even number. Record $s$, the histogram of $n\bmod 4$ and the parity of the sum of carries $\sum_i\lfloor n_i/4\rfloor$. This describes permutation orbits modulo $4D_{16}$. Identify the shifts by $2\mathbf1$ and the action of sign flips on pairs of coordinates. For the minimum in each state choose nearest residues first and if needed correct carry parity at the least extra cost. For the transform, dynamic programming counts choices of the other residue word by histogram and dot product modulo four. The two half shifts add fixed contributions using the carry bits. Divide by two for the identification by $2\mathbf1$.
* All orbits are stable under negation, so only the real parts of characters are needed. The checker verifies the exact square of each transform and its weighted symmetry as cross-checks. The actual tests use only integer arithmetic and rational division.
