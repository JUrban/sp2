# Finding the certificate

The search is optional. Only the two exact verifiers in the parent directory are used for the proof. The search uses NumPy 2.5.5, SciPy 1.18.1, CVXPY 1.10.0, Clarabel 0.11.1, python-flint 0.9.0 and a C++20 compiler. Run in this directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -std=c++20 -O3 -march=native -ffast-math -fPIC -shared kd_fast.cc -o kd_fast.so
python -B kd_sharp.py 5 10 34 remake.npz
python -B kd_fix.py remake.npz remake.json 40 L
python -B ../sharp.py remake.json
python -B ../sharp_cross.py remake.json
~~~

The first step generates a numerical solution by a sequence of semidefinite programs with linear value and derivative equations at the desired zeros. The programs maximize a margin which vanishes quadratically there. The separation step searches simplices in the continuous domain with a compiled evaluator. The solver can report inaccurate solutions. Its status is irrelevant once the rounded certificate passes both exact tests. The last argument of kd_fix.py selects rounding in an integral basis of the 89-dimensional space of solutions of the 14 independent rational equations. The scale exponent is 40. Entries with absolute value 2 in numerical argument arrays denote tagged contacts at half-product 1 in absolute value. An untagged value of 1 tests the limiting polynomial.

The seed.npz file preserves just the floating proposal and parameters of the original run. An environment-dependent optimization can be skipped by replacing remake.npz with seed.npz in the rounding command. Both routes reproduced equality.json byte for byte on the stated system. Numerical reproducibility across compilers and processors is not assumed. The reference run is recorded in discovery.log.

The strict test at 2161 lines can be generated with

~~~sh
python -B kd_pol.py 5 2161 8 40 fresh.npz
python -B kdget.py fresh.npz
python -B ../check.py fresh.json
python -B ../cross.py fresh.json
~~~

Or use strict.npz in place of fresh.npz in kdget.py and check strict.json. The reference JSON for this case is lattice16.json.
