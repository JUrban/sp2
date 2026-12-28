# A subspace with one deletion and two additions

For $|H|=h$ use $H\oplus\langle b,c\rangle$ and the pattern $H^\times\cup\{b,c\}$ with $b,c$ independent modulo $H$. This is the second [remaining rank-five case](../../rank5/README.md) at $h=8$. We look for a common certificate for all $h\ge16$ too. These are attempts until the exact sign checks pass.

The allowed labels are grouped into four types $0,H^\times,b+c,\{b,c\}+H^\times$. The angular kernel uses the constant and standard representations on the nonzero indices of $H$, and both signs for the last type. The key distinction from a two-type kernel is that the sum of two different allowed labels of the same type can be either allowed or excluded. For example $b+i$ and $c+j$ are compatible as inputs precisely when $i=j$. The Fourier tests are affine in $h-1$. The large-group search tests the endpoints and slopes and takes the index Gram matrix to be the identity so that the angular tests are uniform too.

Only the sampled inequalities are solved here. Use NumPy, SciPy, CVXPY and CVXOPT, and run in this directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../../../../solo16:../../../../solo16/translates/search
g++ -O3 -march=native -ffast-math -fPIC -shared nscan.cc -o nscan.so
AA=.5 BB=.1 GROUP=8 INIT=seedfinal IT=24 DENSE=53 RP=3e-5 TA=2.2e-6 TR=1.5e-6 TE=5e-5 TP=3e-8 AB=1.e-6 python -Bu nclean.py 5 6 49 4 16 good9 >good9.log 2>&1
AA=.5 BB=.1 GROUP=16 INIT=seedlimit IT=18 DENSE=51 RP=2e-5 TA=2.e-6 TR=1.e-6 TE=5e-5 TP=3e-8 AB=1.e-6 python -Bu ninfty.py 5 6 49 4 16 goodL >goodL.log 2>&1
python -B export.py good9.npz nine.json
python -B export.py goodL.npz larger.json
~~~

Both seeds contain sampling locations from preliminary searches. Only the 22 grids are read by these commands. The parameters after the Python file specify the number of radial features, half the top angular degree, Laguerre degree, initial grid size and Gaussian scale followed by the name of the output. Each iteration replaces the output file and prints the worst signed errors, first twelve pairs and seven cycles, then the short diagonal and two sets of rays. All errors must be nonpositive and verification is a separate calculation.
## Rerunning the last step

The first pair of searches passed all the sampled checks at their final iterations, yet exact verification detected small violations. For the nine-site witness this concerned the $011$ cycle. For the larger witness it concerned a $111$ pair and the $000$ cycle. A direct search using Nelder–Mead near the local maxima added one point and three points respectively. The resulting grids are [qinit.npz](qinit.npz) and [linit2.npz](linit2.npz). Run in the same environment after building the shared library.

~~~sh
AA=.5 BB=.1 GROUP=8 INIT=qinit IT=10 DENSE=65 RP=3e-5 TA=2.2e-6 TR=1.5e-6 TE=5e-5 TP=3e-8 AB=1.e-6 python -Bu nclean.py 5 6 49 4 16 q9 >q9.log 2>&1
AA=.5 BB=.1 GROUP=16 INIT=linit2 IT=9 DENSE=71 RP=2e-5 TA=2.e-6 TR=1.e-6 TE=5e-5 TP=3e-8 AB=1.e-6 python -Bu ninfty.py 5 6 49 4 16 qL >qL.log 2>&1
python -B export.py q9.npz nine.json
python -B export.py qL.npz larger.json
cmp nine.json ../nine.json
cmp larger.json ../larger.json
~~~

The final logs are [q9.log](q9.log) and [qL.log](qL.log). Only sampling locations are read from the two input archives. Numerical optimization can vary across platforms. The verification reads the checked-in JSON files directly and needs no optimization.
