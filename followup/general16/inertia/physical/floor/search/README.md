# Reproducing the shell lists

The proof starts with [the two integer lists](../source.txt) and uses python-flint. Nothing here is an input to the verification.

We adapted the [earlier numerical search](../../../thick/pair/search/README.md). In addition to both lists of masses and the two continuous corrections inside the balls, the program optimizes the density before thinning. To constrain the counts after thinning, multiply the corresponding upper limits by the variable density divided by a fixed target density. I used .09488 here. This leaves enough room to thin a little further afterwards. Three cubic tests and both fourth powers are active as constraints. The last two targets were 7100 and 7150.

The arrays `za` and `t` in the archive give the final grids of lengths divided by $2$ and $\sqrt{9.5}$. I refined the physical grid around active points of earlier searches and tried new spectral grids near the peaks after imposing the two fourth powers. The sampled LP uses 75 nodes in each ball, projects off the equations using an SVD and reserves a margin of .012 in the sampled exterior inequalities. Even a small error in the equations can spoil positivity. After rounding the radii, correct the masses by least squares to make the accurately solved interior coefficients close to the quadrature values. The contact mass is held fixed. This is the same idea as in the earlier search.

From this directory, for example with Python 3.12.3, NumPy 2.5.5, SciPy 1.18.1 and python-flint 0.9.0, use

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python optimize.py /tmp/new-seed
python - <<'PY'
import numpy as np
a, b = map(np.load, ['seed.npz', '/tmp/new-seed.npz'])
assert set(a.files) == set(b.files)
assert all(np.array_equal(a[k], b[k]) for k in a)
PY
python correct.py
```

The optimization reads only the two grids from the archive. On the original setup all 11 arrays agree exactly and the last command reproduces every byte of the input lists from the saved seed. SciPy warns that two options go directly to HiGHS. Other numerical libraries can return slightly different answers. The proof checks are separate from this experiment.
