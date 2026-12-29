# First exceptional inner products with errors

[Five-page paper](pivots.pdf) · [TeX](pivots.tex) · [Plan](plan.md) · [Earlier integral test](../order/order.pdf)

Order two lists of vectors in a ball of radius two about zero in $\mathbb R^{16}$. In each column of their inner product matrix find the first entry more than $\epsilon$ from the integers. Retain the entry if it is at least $\eta$ from the integers. At most **64 different rows** contain retained entries if
$$
0<\eta\le1/2,\qquad 0\le\epsilon\le0.0095(2\eta)^{65/49}.
$$
For example $\eta=1/10$ permits $\epsilon=0.0011$. The exponent is best possible for arbitrary lists with these norm bounds. The row count also holds if the orders are chosen after seeing all entries.

* Theorem 1 works with arbitrary dimension, norms, several multiples and additional reference vectors. Each row or column of the additional square array needs products within the tolerance against all the opposite vectors. Nonsingularity is checked on the **rounded** intersection.
* Lemma 2 recovers two large determinants even when the lower triangular entries are unrestricted. In elimination, a first exception without a sufficiently large index change pays through a diagonal position in the larger determinant.
* Proposition 4 constructs examples testing the exponent at every list length above the dimension using rank-one updates of positive definite matrices. It does not impose packing constraints.
* Corollary 5 compares individual exceptional degrees. If $w$ entries fail the test at $\epsilon$ in a symmetric Gram array with integral diagonal, deleting at most $8\sqrt{w}$ indices suffices to obtain agreement within $\eta$. Count $w$ on ordered pairs.

Run the following command here to verify all tabulated constants, including those for $2\le q\le 16$. This uses Python standard-library integer arithmetic. The rest of the proof is analytic.

~~~sh
python3 -SB constants.py | diff -u constants.log -
~~~

The main question is how much nonintegrality can be forced or forbidden by density. The result above controls exceptional entries conditionally. It supplies no density upper bound by itself.
