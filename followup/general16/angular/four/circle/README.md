# Higher four-point tests on contact directions

**[An all-degree four-point obstruction in dimension sixteen](infinite.pdf)** · [Source](infinite.tex) · [Single-command check](replay.sh) · [Table](both2500.json) · [Five-slot extension](extend/README.md)

The second level of [de Laat, Leijenhorst and de Muinck Keizer, program (1.1)](https://arxiv.org/pdf/2404.18794#page=3) gives an upper bound **at least 5000** for the kissing number in dimension sixteen, even with no degree cutoff. This is a lower bound on the method. It neither constructs a code of that size nor bounds the kissing number from above. The proof is a research draft for review.

**[A second law](across/README.md)** passes all three rows at 5000 simultaneously, excludes two impossible patterns, and gives a smooth version. A separate binary test detects both laws. The counts in the table below refer to the first law.

| Tests applied to the same local probabilities | Formal directions surviving |
|---|---:|
| Full second level, arbitrary labelled pair squares, up to two marks, positive measures through five directions | 5000 |
| Also the ordinary cap inequalities, conditionally on three marks for every axis in the marked span | 4706 |
| Also the projected cap inequalities throughout that span | 4586 |

The last two thresholds are exact for this table on subsampling whole lines. At 4708 and 4588 respectively the relevant tests detect a violation. At exactly 4320 directions the mean touching degree still exceeds 297.10 against 280 for Barnes–Wall. See Sections 9 and 10. Arguments linking distinct contact stars are outside the obstruction.

### Verification

Run the following from this directory, preserving the parent directory's Python files. Use Linux with 64-bit long, Python 3.10 or later, a C++20 compiler supporting signed 128-bit temporaries and GMP with its C++ headers. Use a local scratch directory with at least 3 GB free. The first command accepts a worker count from 1 through 20. It cleans its temporary files on normal exit.

~~~sh
bash replay.sh 16
python3 -ISB extend/audit.py both2500.json extend/extension.json.xz
~~~

* [Orbits and Gram matrices](linecheck.py) and [all marked degrees](testmarks.py) with [integer arithmetic](../integral.py). Compare [output](both2500.mark).
* [Shared endpoints](overlap.py) with [uniform projection estimates](meet.py). Compare [output](overlap.log).
* [Disjoint edges](fourtail.py) with the dimension and orthogonality identity in Section 4. Compare [cutoffs](fourtail.log).
* [Recurrence setup](propagate.py), [coefficients and rounding](rational.py), [small-degree check](turn.py), [integer recurrence](trig.cpp), [jobs](batch.py) and [Schur tests](finish.py) with [128-bit updates](lower.cpp). Compare [final results](infinite.log). The constant block has order four. The other 818 matrices have orders at most 515. A separate exact computation through total degree 26 using the method in [the earlier paper](../frames.pdf) can be repeated with `python3 -ISB linecheck.py 26 both2500.json` and compared with [its log](both2500.log).
* [Ordinary cap test](capspan.py) and [projection test](tangent.py). Compare [ordinary](capspan.log) and [projected](tangent.log) results.
* The optional [positive extension](extend/README.md) has its own [integer marginal check](extend/audit.py). It is required for Proposition 8's five-slot assertion only.

The optimization used to find the table is separate. Its parameters in [lmark.py](lmark.py) were grid 54, 2500 lines, degree 24, CUT=.1, SHARE=.07, ANCHOR=15 and HASM=19. The angular support has absolute products 0, 1/8, 1/4 and 1/2. All entries of the final witness are integers.

## Earlier partial tests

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
