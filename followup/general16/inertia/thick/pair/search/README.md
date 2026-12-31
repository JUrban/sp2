# Locating the two positive measures

None of these files are dependencies of the proof. To reproduce the search with single-threaded BLAS from this directory run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python search.py
python correct.py trial
diff -u ../atoms.txt candidate.txt
```

The numerical environment here is NumPy 2.5.5, SciPy 1.18.1 and python-flint 0.9.0. Floating point LP solvers can give different results. For a restart use `python correct.py` which reads [seed.npz](seed.npz), the original grid solution.

The LP in [search.py](search.py) uses a 75-node quadrature in each ball. Its variables are the weighted density values and both lists of shell masses. The integral equations are extremely ill-conditioned with masses fixed. Orthogonalize the rows of the **joint** linear system including the mass variables and subtract these constraints from the positivity inequalities. Maximize the minimum exterior density on two grids, relative to the constant background. The first 12 frequency shells have prescribed radii and small mass ranges. Further normalized radii range up to 2.6. Contact mass is at most 6800.

[correct.py](correct.py) fixes contact mass to 6800 and recomputes the signed interior solutions in high precision with [precise.py](precise.py). Adjust the other positive weights by regularized least squares to recover the low Jacobi projections implied by the numerical quadrature. The correction at each weight is less than two parts in a hundred million. Save the masses rounded to multiples of $10^{-50}$. This last step is specific to the shell grid used here. Every proposed set of data must be checked afresh with the proof programs one directory up.
