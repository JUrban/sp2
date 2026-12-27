# Searching for the cyclic certificate

Run in this directory. The integer proof does not depend on these files. The following commands export the witness from the floating-point solution and check that the export matches.

~~~sh
python -B export.py solution remake.json 1
cmp remake.json ../witness.json
~~~

For the optimization install NumPy, SciPy, CVXPY and Clarabel. Start from the saved grid of scalar, triangular and angular cuts obtained during earlier trials.

~~~sh
export PYTHONPATH=$(cd ../.. && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared kdy.cc -o kdy.so
INIT=grid IT=12 DENSE=88 python -Bu search.py 59 6 6 .29 1 2 new.npz
python -B export.py new new.json 1
python -B ../verify.py new.json
python -B ../cross.py new.json
~~~

The arguments to search.py give the Laguerre degree, half of the top angular degree, radial basis size, width, taper exponent, exponent in the retention probability, and output file. The last argument of export.py here is the taper exponent. The exporter defaults to the other parameters of this run. The C++ routine estimates maxima between the sampled points. Its output is used to add further constraints. Floating-point solver behavior can vary and all candidate results require a fresh exact check.
