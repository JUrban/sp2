# Five translates, sampled tests

Only the sampled inequalities are solved. The numerical estimates are not certificates. Run here with NumPy, SciPy, CVXPY and CVXOPT.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../../../solo16:../../../solo16/translates/search
H=1 python -B cube.py .25 7 6 55 21 16
~~~

The arguments are the lower bound on squared length divided by four, number of radial coefficients, half angular degree, Laguerre degree, triangle mesh size, and Gaussian scale on the squared length divided by four. See [the reduction](../cube.md) for the signs and normalizations.
