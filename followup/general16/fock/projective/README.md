# Testing several scales on a common distribution of pairs

[Proof of the constraints](identity.md) · [Plan](plan.md)

The [balanced projection theorem](../projection/README.md) compares a
probability on differences to a Gaussian. If instead we use weights
one at every sampling point, we can link different scales. Identity
(1) compares the range projections after multiplying by one more
coherent kernel. It gives exact linear equalities between entries
of a radial matrix of inner products. There are also inequalities in
every Laguerre degree.

## Diagnostic outcome

The test at eight simultaneous scales fails to reject any of three
**discretized numerical** inputs. There is no conclusion of exact
feasibility or of realizability. Keep this line at low priority for
the density problem until there is an additional ingredient.

* The Barnes–Wall control used the theta coefficients through squared
  distance 122. The optimization at cutoff 78 failed with a numerical
  error. Cutoffs 95 and 122 gave small residuals. The latter is stored.
* The [cyclic three-point obstruction](../../uniqueness/cyclic/README.md)
  uses all seven atoms and a continuum discretized by two-point
  Gaussian quadrature on each interval through squared distance 78.
  Its density is about 1.032 times the target.
* The [unrestricted density fit](../../tapered/README.md) uses the
  dual variables of a finite numerical optimization. Combine the two
  types of pair tests and the prices from triangles with a long edge.
  Merge distances in bins of width 0.22 in the squared distance,
  keeping a weighted mean per bin. Reduce the tested number density
  by 0.02 percent to allow for truncation and the finite fit. Even
  without merging, the original fit misses ordinary Gaussian
  positivity by about 0.005 percent at some small scales.

[Direct residual checks](audit.log) include the fitted grid, denser
radial sampling and extra Laguerre degrees through 40. The largest
residual in the scale equations was below $6\cdot 10^{-11}$. A
[second calculation](delta.log) uses the positive differences of
operators from (1), with extra plane waves and the first thirteen
Laguerre degrees. It also finds no violation. This test on the
given grids does not estimate errors at omitted distances, degrees
or frequencies.

## Reproduction

The saved matrices and logs are in the three pairs of files starting
with m2. The checks use NumPy and SciPy. The optional fitting stage
uses CVXPY with Clarabel, about 6 GiB in the largest recorded run.
Run these commands in this directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B audit.py
python -B delta.py m2{bw,cyclic,tapered}.npz
~~~

For a fresh refit choose a different save prefix. The data reader
uses the two sources linked above in the working tree.

~~~sh
export DEG=10 SCALES=.35,.395,.435,.48,.53,.58,.635,.675
export GK=2 QUANT=.22 FACTOR=.99980 SAVE=new
CUT=122 python -B multi.py bw
CUT=78 python -B multi.py cyclic tapered
~~~

The earlier single-scale search is in [probe.py](probe.py).
The heights in that program are upper optima of a sampled problem.
Reaching one is necessary for the normalization condition.
