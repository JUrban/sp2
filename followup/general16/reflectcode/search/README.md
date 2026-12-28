# Five translates, sampled tests

Only the sampled inequalities are solved. The numerical estimates are not certificates. Run here with NumPy, SciPy, CVXPY and CVXOPT.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=../../../solo16:../../../solo16/translates/search
H=1 python -B cube.py .25 7 6 55 21 16
~~~

The arguments are the lower bound on squared length divided by four, number of radial coefficients, half angular degree, Laguerre degree, triangle mesh size, and Gaussian scale on the squared length divided by four. See [the reduction](../cube.md) for the signs and normalizations.
## Adaptive tests

[cuts.py](cuts.py) adds a positive semidefinite matrix $W$ at each even harmonic. It contributes $W$ on the same label and $-W/6$ on incident labels, with zero elsewhere. This is the Laplacian of the line graph of $K_5$ divided by six, tensored with $W$. Apply the same rule to the angular diagonal. The different weights improve the preliminary bound. The script also tapers each radial Chebyshev polynomial by $(2-s)(1-\delta(s-1))^e$. The default is $\delta=.55$ and $e=4$.

The separation tests for the four pair types and three cyclic constraints use [a floating point evaluator](collide.cc). No equality or sign test in a proof depends on this evaluator. In the same environment as above run

~~~sh
g++ -O3 -march=native -ffast-math -fPIC -shared collide.cc -o collide.so
MODE=0 IT=15 python -Bu cuts.py 6 6 49 9 16 initial
MODE=2 IT=18 QX=.63 CAP=277000 BMAX=2.52 INIT=initial python -Bu cuts.py 7 6 55 6 16 attempt
~~~

The first three arguments are the radial size, half angular degree and Laguerre degree. Next come the initial mesh size, Gaussian scale and file prefix. Each solve saves a new NPZ file, replacing the previous one with this prefix. The displayed value after the elapsed time is an estimate of volume per site. The following line displays ten sampled violations, whose positive values rule out using that iterate directly.

Mode zero has no correction. Mode one uses [the cubic weight](../collision.md). Mode two uses the same proof with
$$
 W(a,b)=\min(1,80(b-L),80(B-b))
 \max(-2,1-3(a+b-4)/(2(b-L)))
$$
for $L<b<B$, and zero elsewhere. The multiplier outside the maximum is common to all the companions of a long line. The proof of (1) is unchanged because if the sum is positive the multiplier is positive and none of the terms can be cut off at $-2$. In either of the last two modes set the cap to at least the last number printed by the following test for the chosen $q,B$.

~~~sh
python -ISB ../count.py .63 2.52
~~~

The sample runs in [the log](smoke.log) test both implementations on a small mesh. The first mesh typically overestimates the volume bound considerably.
## Reproducing the final witness

The final [search script](polish.py) uses a second parameterization for extrema in the band and revisits all ten families of constraints after each step. With the environment and shared library above, run

~~~sh
QX=.63 CAP=276148 BMAX=2.52 RP=1e-6 TA=7e-7 AB=7.e-7 TR=1e-6 TE=1e-5 \
  DENSE=83 INIT=sg3 ADD=ex3 IT=24 python -Bu polish.py 7 6 55 5 16 rerun
python -B export.py rerun.npz candidate.json
cmp candidate.json ../five.json
~~~

[Initial grids](sg3.npz) and [extra cuts](ex3.npz) are from previous iterations. Only the ten arrays of sampling locations and seven arrays of extra sampling locations enter the search. With these data, the [original run](p3.log) and [replay](replay.log) gave the same integers. Results from the numerical optimization may vary on other systems. To skip the optimizer and repeat the rounding, pass [p3.npz](p3.npz) as the first argument of export.py. The independent job of verifying the witness uses [the files one directory up](../README.md) and does not rely on any search code or sampled signs.
