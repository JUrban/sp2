# Numerical test on two extended Hamming masks

This is an experiment on the [two-block model](../plan.md). The target is 4096 words, with no restriction on odd squared distances. There are $2^{24}$ possible words. Numerical iterations here give **neither a packing nor a certified upper bound**.

## Experiment

Average over translations in the XOR coordinates and the linear symmetries in the plan. Let $A_x$ denote the probability of occupation at $x$ conditional on occupation at zero and $T_{xy}$ the corresponding joint probability. Then both $T$ and $(A_{x+y})_{xy}-T$ are positive semidefinite by conditioning on the occupancy of zero in the unconditioned second moment matrix and dividing by the single-site occupancy. The variables respect the symmetry of all three sites, vanish at forbidden pairs, agree on repeated indices and are nonnegative.

* The single-block orbit enumeration is in star.cc. With 4096 symbols and origin fixed there are 1240 orbits on ordered pairs of symbols. The invariant matrices have an orthonormal basis of normalized orbit indicators.
* dec.py computes the product table by counting choices of an intermediate symbol for a representative in each orbit. It finds simple matrix blocks by restricting left multiplication to eigenspaces of generic symmetric right multiplication, discarding equivalent copies. Dimensions square and sum to 1240. An orthogonality check for the resulting transform gave an error below $10^{-13}$.
* move.py takes the symmetric square for interchangeable blocks and uses the projection algorithm of the [earlier search](../../../blocks/last/search). There are 136 orbits on displacements and 108384 allowed triple variables after identifying permutations of three distinct sites. The largest positive semidefinite block has order 288. known.py initializes at the 4096-word example from the plan.
* pair.py gives the pair LP alone, about 4618.6833. The projection search optimizes $\sum A_x$. repair.py tries to use its matrices to separate cardinality 4096 via the pair LP and the equations counting additional sites over a distinct ordered pair. For a test cardinality $M$ there are $M-2$ such sites per occupied pair. A strictly negative upper estimate in the row labelled “bound on 0” would indicate numerical exclusion at the tested size. At size 4096 one can hope for zero since the example exists.

## Replay

From this directory with a C++20 compiler and Python with NumPy and SciPy installed, run in scratch space.

~~~sh
src=$PWD
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=$src/../../../blocks/last/search
cd "$(mktemp -d)"
g++ -std=c++20 -O3 -march=native "$src/star.cc" -o star
./star
python "$src/dec.py"
python "$src/pair.py"
python -u "$src/move.py" 80 500 401 1.8 h1
python -u "$src/known.py" 130 140 1301 1.86 h2
python -u "$src/move.py" 80 500 1801 1.91 h3 h1.npz
python -u "$src/repair.py" h1 h2 h3
~~~

poly.py and poly.log are separate spherical LP tests of the common-contact problem. The [exact result on even unimodular grids](../../edge/README.md) uses more geometry than either spherical LP.
## Initial logs

Using the transform above with the equivalent unsimplified diagonal weights, I obtained [these residuals](report.log). A sample launch also passed with the cleaned code.

| Initialization | Steps | Objective | Odd mean | Projection error | Postprocessed estimate at 4096 |
|---|---:|---:|---:|---:|---:|
| [Default](h1.log) | 401 | 4434.68 | 795.65 | 21.11 | 840.26 |
| [Known example](h2.log) | 1301 | 4101.20 | 12.13 | 0.42 | 217.86 |
| [Continued from first row](h3.log) | 1801 more | 4172.44 | 230.23 | 1.99 | 120.80 |

The small excess over 4096 in the middle row is misleading as a measure of closeness to a proof. Its residual estimate is the weaker of the two long runs. In particular these data do not establish that the three-point test could attain 4096.
## Longer run on the known example

The [additional run](h4.log) and [postprocessing](rep4.log) used

~~~sh
python -u "$src/move.py" 130 140 6001 1.91 h4 h2.npz
python -u "$src/repair.py" h4
~~~

After another 6001 steps the objective was 4099.24, mean odd count 9.58, projection error 0.133 and postprocessed estimate 48.86 at 4096. This is still inconclusive. The improvement in the residual per step makes continued runs of the same kind unattractive.
