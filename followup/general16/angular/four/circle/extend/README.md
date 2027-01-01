# Positive extension to five lines

[Data](extension.json.xz) · [Integer verifier](audit.py) · [Output](extension.log) · [Search](fill.py) · [Four-line table](../both2500.json)

**Claim.** The 801-row four-line law extends to an exchangeable, independently sign-invariant law of five unit vectors with all $5$-by-$5$ Gram matrices positive definite and all absolute products in $\{0,1/8,1/4,1/2\}$. This holds before imposing second moments of sums of probes at three marked slots. The projected cap inequality in the [four-point draft](../infinite.pdf) shows why the latter distinction matters at 4588 or more directions.

**Verification.** Each entry is an integer row of length eleven. Use the first ten entries as the strict lower triangle of a Gram matrix in row order, add diagonal entries 8 and divide by 8. The last entry is its mass before normalization. Select a row by mass, realize the Gram matrix, independently randomize the signs, permute, then apply a uniform orthogonal transformation in dimension sixteen. After dropping a uniformly random vertex one obtains the law of the four-slot restriction. Its signed permutation orbit probabilities are proportional to the totals of the masses over the five faces, counting repeated faces. Within each orbit the probability is uniform. The original table uses equal numbers of sign and permutation images per row, retaining repetitions, so it suffices to compare these totals to the original row weights. The program performs this comparison by cross multiplication and also checks all strict Schur pivots of each integer Gram matrix.

~~~sh
python3 -ISB audit.py ../both2500.json extension.json.xz
~~~

There are 121746 rows and the total mass is 24000000000000006840000000000. No computation outside the standard library is needed for verification.

**Finding a witness.** The optional search appends a fifth vector to every row in the four-line table using each of seven signed products against each old vector. Discard singular or indefinite matrices and those with a four-face outside the support. Group the remainder by the sorted five orbit indices of the four-faces. Entropy scaling of the incidence matrix already approximates the desired marginal closely. For exact correction reserve mass on the 801 extensions obtained by adjoining a perpendicular fifth vector. In decreasing order by number of nonzero products the resulting incidence matrix is triangular. Dropping a nonisolated vertex strictly decreases the number of nonzero products. The diagonal is the number of isolated vertices after adjoining the new one. The final correction is by integer elimination, and the witness is then checked separately. Numerical precision is irrelevant to the claim. With NumPy on a Linux x86-64 machine the search can be repeated using

~~~sh
W5=/tmp python3 fill.py ../both2500.json /tmp/extension.json
python3 -ISB audit.py ../both2500.json /tmp/extension.json
~~~

**Scope.** The probabilities for any subset of at most five slots now have a consistent positive realization. At $n$ slots the total mass corresponding to a set of five among all the slots has its usual multiplicity. There is no assertion of a simultaneous realization on all the slots, or of positivity of the additional five-point moment matrices.
