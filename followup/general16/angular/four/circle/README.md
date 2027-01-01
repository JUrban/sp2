# Higher four-point tests on contact directions

[Plan](plan.md) · [Earlier four-point paper](../frames.pdf) · [Integer checks for the two axes](directions.py)

At formal size **4350** an [array](frame4350.json) passes the full pair-indexed tests with separate distance weights to degree **16**. A [second array](axial6050.json) at size **6050** passes every degree when testing the two frame axes with separate weights. Both also pass all marked tests up to one mark. These are lower bounds on the corresponding methods. Neither distribution is a construction of a spherical code. The tests have no two-mark assumption.

## Statement for the two frame axes

Let $x,y$ be distinct directions at a common center. Put $e=(x+y)/|x+y|$ and $f=(x-y)/|x-y|$. The tables avoid antipodal pairs. In the formal second moment of Section 3 of the [earlier paper](../frames.pdf), one may use any sum of the form

$$ F_{x\cdot y}(e,f)=A_{x\cdot y}(e)+B_{x\cdot y}(f). $$

The functions may be chosen separately for every distance. Take square-integrable functions on the unit sphere, replacing $B$ by its even part. Expand in spherical harmonics. Orthogonality under joint random rotations and the addition formula make each degree independent. For a fixed degree $k$ use a matrix indexed by a distance and an axis. Use both axes for even $k$, just $e$ for odd $k$, and just one copy at degree zero. Each entry is the sum of the three contributions in the second moment (3.2) with the normalized degree-$k$ Gegenbauer polynomial evaluated at the product of those two axes. Finite truncations suffice by Cauchy–Schwarz and convergence in mean square.

The [integer calculation](directions.py) uses the Gram and coincidence multiplicities from [paired.py](../paired.py). The frame axes have squared lengths $R_i=2(B\pm t_i)$ before normalization, with $B$ the common product denominator and $t_i$ the numerator. The four cross products are consequently integers divided by $\sqrt{R_iR_j}$. In positive even degree the signs chosen for the two difference axes do not matter. The two off-diagonal entries between different axes at equal distance agree by interchange symmetry. As in [integral.py](../integral.py), clear radicals by positive diagonal congruence, round entries down with a full matrix-order allowance on the diagonal, and check lower Schur pivots. For the infinite tail take the absolute value bounds from Section 2 of the paper at $2D=164$. Retain contributions from equal axes on an equal pair on the diagonal. Every remaining argument has modulus less than one. The comparison matrix is positive definite. Taking a principal submatrix also covers the odd degrees.

Run these from this directory. The input files are the only required data.

~~~sh
python3 -ISB -c "import sys;sys.path.insert(0,'..');import integral,paired;path='frame4350.json';integral.verify(path,marks=1);paired.check(path,16)"
python3 -ISB -c "import sys;sys.path.insert(0,'..');import integral;integral.verify('axial6050.json',marks=1)"
python3 -ISB directions.py 82 axial6050.json
~~~

[First log](frame4350.log) · [Second log](axial6050.log)

## How we found the tests

[Scan](scan.log) the size-5100 array from the earlier work. Its degree-15 block with second part zero has a normalized minimum eigenvalue near $-23.9$. Looking at the first few transverse degrees at the endpoints hides this failure. Using the bisector alone gives about $-20$. See [endpoint data](endpoints.log) and [frame axes data](bisectors.log). Several of the even degrees see a large additional effect from the difference direction. On reoptimization the law can change substantially. Two initial fits using the axes through degree 32 had further failures in degrees 33 and 34. Extending to 50 was enough for the final 6050 table.

Numerical work uses a short recurrence in the complex circle basis. [Step coefficients](turn.py), [Python evaluation](circle.py), [C++ evaluation](spin.cpp), [scan](scan.py), [projection to smaller spaces](branch.py), [cross-checks](consistency.py), [log](consistency.log). The solver uses [axis.py](axis.py) and optionally [saddle.py](saddle.py) with [grouped normal equations](buckets.cpp). The latter eliminates the tetrahedron weights first. None of these numerical routines is used by the integer checks above.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=.. WC=$(mktemp -d)
g++ -std=c++20 -Ofast -march=native -shared -fPIC spin.cpp -o "$WC/spin.so"
g++ -std=c++20 -Ofast -march=native -shared -fPIC buckets.cpp -o "$WC/buckets.so"
python3 consistency.py
python3 scan.py 34 ../fourteen5100.json
BISECT=1 python3 branch.py ../fourteen5100.json 34
DUAL=1 GROUP=1 REFINE=2 MAXIT=49 AXIS=50 TOL=2e-7 PIVOT=1e-12 MARGIN=0.25 SAVE="$WC/test" python3 axis.py 57 6050 -1
python3 ../rounds.py "$WC/test.npz" "$WC/test.json"
~~~

The example search can return a nonoptimal numerical status. Always run the exact checks on the exported table. For 4350 use the [older solver](../custom.py) with support 57, EXTRA=16, MARGIN=0.25, PIVOT=1e-12, REFINE=2 and MAXIT=56. The saved law passed after an iteration-limit warning.
