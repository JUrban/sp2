# Optional numerical search on the last partition

Use a separate working directory and set SEARCH to the absolute path of this directory. Dependencies are NumPy 2, SciPy and python-flint. The environment variable for the Python path points to the directory containing the earlier pair search, two levels above this one.

~~~sh
export PYTHONPATH="$SEARCH/../.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python "$SEARCH/known.py"
python "$SEARCH/choose.py"
python "$SEARCH/drl.py" 30 40 837 trial
python "$SEARCH/resume.py" trial.npz 30 40 1531 1.75 again
python "$SEARCH/export.py" again.npz trial.xz
python "$SEARCH/../verify.py" trial.xz
~~~

[scheme.py](scheme.py) sets up orthonormal coordinates on the ordered triangle types. The rows use tensor products of the functions in the proof multiplied by the square roots of multiplicities and divided by lengths and the square roots of orbit sizes. The row transformations are checked for orthogonality. [known.py](known.py) counts the triangles of a length-sixteen extended Hamming code repeated in the two opposite sectors. It checks the matrix projections and affine consistency, with [example output](known.log).

[drl.py](drl.py) uses a Douglas–Rachford iteration between the semidefinite cone and the equations and nonnegativity conditions in the triangle variables. The first matrix is scaled by 30. A few alternations between the two kinds of variables suffice for the approximate least-squares step, with the pair objective added. The restart recalculates the dual matrix from the spectral projection and changes the relaxation parameter. [dual.py](dual.py) and [repair.py](repair.py) were exploratory ways to assess a candidate, first with a separate cap on the triangle probabilities and then imposing the exact masses of 4097-word codes.

[cap.py](cap.py) uses the exact triangle masses at size 4096, pair Fourier inequalities and the lower bound 63/64 on mean odd degree to look for a contradiction with the proposed test matrices. [export.py](export.py) rounds factors of the two test matrices, clears the normalization factors and exports the multipliers of the small extra linear program. [Search output](exp2.log) records the source of the final witness, which was taken from iterations 836 and 1530 counting from zero. The [pair search](choose.py) for the parity argument uses a separate linear program and exact projection onto the active equations if necessary.

Floating point behavior can vary between installations. Use the exact verifiers in the parent directory on the supplied tables to check the theorem.
