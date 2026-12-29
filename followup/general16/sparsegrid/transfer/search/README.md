# Numerical test of the mixed-shell relaxation

These are exploratory floating-point calculations. No exact claim, feasibility proof or counterexample depends on them.

The [script](recreate.sh) generates the two shells in doubled coordinates. It uses the same five isometries as in the [outer-only calculation](../../star/README.md). For each shell it moves one point to a base point. Stabilizer generators there give the possible second points. It then partitions the remaining choices for a third point under sampled stabilizer generators fixing the first two. The counts at these stages are 15 and 22 for second points, then 2095 and 8703 for triples anchored in the respective shells. The numerical block construction takes a real symmetric combination of the relations, diagonalizes it on each of the smaller fibers and uses a second combination to align matching eigenspaces. The sums of squares of the resulting block dimensions reproduce both counts.

The [optimization](model.py) uses one population in each shell. Its variables are triple probabilities and marked probabilities including the opposite of the first point. It uses identities from permutations, conflicts, repetitions and the two populations. The matrix of products of two membership indicators is positive semidefinite when restricted by inclusion of a fixed point, with or without its antipode, or by exclusion of the fixed point. These are the three kinds of block constraints. The standard test also caps some projections to small groups. In particular at most six outer points can have product $-2$ with a given one by the cap bound. At most sixteen can have product $-3/2$ with an inner root. At most two roots have product $-3/2$ with an outer point by summing their vectors and using their nonpositive pair products.

## Reproduction

In an empty directory run the script by absolute path using Bash. It needs Python, NumPy, SciPy, CVXPY and Clarabel. Allow a few GB for intermediate files. It runs on one core. The last two calls can be repeated without rebuilding the blocks. Keep the CPU and thread settings at the start of the script.

[Trial log](trial.log) includes a fresh rebuild of all inputs.

* With $m=1,n=496$, the objective is $-a+b_5/35$ following the [first plan](../plan.md). The combination $16m+n-a+b_5/35$ ought to be at most 512 if that transfer is valid. The numerical optimum exceeds 512 by about **6.09**, with reported status `optimal_inaccurate` and maximum constraint error below $6\cdot10^{-8}$ in solver units. The later inequality with $(b_5+b_7)/32$ would be stronger.
* With $m=4,n=449$ exclude squared distance five between any points. The relaxation still appears feasible, status `optimal_inaccurate` and maximum constraint error below $5\cdot10^{-8}$. This run uses a constant objective. It does not impose that the four labels be independent or in a particular family of maximal totally singular subspaces. The [shared-coordinate proof](../../halves/README.md) shows that the only unresolved case at these populations has that additional structure.

The log suffices to diagnose that this model needs more constraints. A local configuration realizing the returned numbers has not been found.
