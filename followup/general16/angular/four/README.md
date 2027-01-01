# Four angular points around one centre

**[All degrees at size 5000](circle/README.md)** · [Proof](circle/infinite.pdf). The entire second level of the independent-set hierarchy accepts the four-direction measures, including unrestricted pair functions. So do all conditional second moments with up to two marked points and positive measures on configurations of up to five points. At 4586 the example passes the additional projected cap inequalities after conditioning on three marks. This gives limits on the method for the kissing number. The general packing problem still needs other input.

[Proof](frames.pdf) · [LaTeX](frames.tex) · [Exact replay](proof.py) · [Log](proof.log) · [Plan](PLAN.md)

The centre is an additional point. On the unit sphere in dimension sixteen the target is 4320 directions, with all products at most 1/2. We test distributions of all six products on four directions, with exact consistency under marginalization and relabelling. The examples below limit particular classes of proofs. **No packing or kissing code of the listed sizes is claimed.**

| Formal size | Degrees with two marks | Pair-indexed degrees | Certificate |
|---:|:---:|:---:|---|
| 5000 | all | all | [Table](circle/both2500.json) |
| 6100 | all | 0 | [Table](mark6100.json) |
| 6100 | omitted | 0 to 8 | [Table](s6100.json) |
| 6300 | omitted | 0 to 10 | [Table](ten6300.json) |
| 5450 | omitted | 0 to 12 | [Table](twelve5450.json) |
| 5100 | omitted | 0 to 14 | [Table](fourteen5100.json) |
| 5700 | all | 0 to 8 | [Table](w5700.json) |

All rows also pass **every** degree with zero or one mark. Two marks fix an ordered edge, project the other points perpendicular to it, and group by both products with the edge. Pair-indexed degrees concern the second moment of a sum over pairs. The polynomial on an edge can be chosen independently for each value of its product. Even degree zero includes the covariance of every pair count. Both degree-eight tables fail in degree nine, as shown by exact negative principal minors. Reoptimization at higher degrees is a separate question.

**Comparison with the 24-cell proof.** [Theorem 3](frames.pdf#page=7) uses the precise Fourier cutoffs of [de Laat, Leijenhorst and de Muinck Keizer](https://arxiv.org/abs/2404.18794), program (4.1), in dimension sixteen. With representation size at most 14 and total degree at most 16, the bound is at least **7100**. The [exact table](compareAll7100.json) also passes every degree through one mark. At high representation degrees this test allows less freedom in the product dependence than the tests above. This result is independent of how the sign conditions are checked. A [joint table](joint6050.json) passes both those cutoffs and all the marked tests at **6050**. When both cutoffs are 16, the same table passes at **7100**, covering the square of any pair sum with an endpoint polynomial of total degree at most 16. The higher-degree and infinite-degree pair-indexed problems are open here.

**Testing realizability.** In [Section 5](frames.pdf#page=8) fixing two directions produces an immediate contradiction at 7100. For a pair of product $-0.090301$ the law predicts over 13.09 directions making product half with both. At most ten are possible. Even the joint law at 6050 fails a three-anchor count by a factor above four. These tests are valid on arbitrary codes. They use the separation of two different candidates for the next point. Large violations can occur at rare anchors, and the loss on reoptimization matters.

## Verification

Run the following command here. Only standard Python is needed.

~~~sh
python3 -S proof.py
python3 -SB conditional.py compareAll7100.json compare7000.json compareAll6800.json joint6050.json mark6100.json w5700.json fourteen5100.json |diff - conditional.log
~~~

* [Marked tests](integral.py) use integer Schur complements with downward rounding. The infinite tail uses a matrix of absolute bounds from spherical integrals.
* [Scalar covariance](variance.py) can reject examples that pass all marked tests. The [first example at 5900](s5900.json) fails this criterion. [Reoptimization at fixed products](b5900.json) repairs it. See [discussion](marked.md).
* [Pair-indexed tests](paired.py) check all the polynomial blocks in the specified range, with coefficients from [exact descent](descent.py). Section 3 of the paper gives the recurrence and its proof. Section 4 describes the additional compression for the comparison with the 24-cell. The [numerical version](total.py) has a separate [test](totalcheck.py) comparing the coordinate systems.

## Numerical experiments

None of these programs is needed for verification. The searches use NumPy, SciPy, Clarabel or CVXOPT, and a C++ compiler for acceleration. Use a single BLAS thread for each search.

* [Three-point supports](supports.py) optimize the positions of small sets of products. [Orbit enumeration](blocks.py) uses a common distribution for all tetrahedra. Small numerical cutoffs avoid nearly singular projections during the search. Only the exact tables are used in the theorem.
* [Conic model](search.py) includes the marked inequalities and explicit marginal variables. [Pair terms](extra.py) use the [zonal matrices](zonal.py) with numerical whitening. [Geometry tests](regression.py) and [full pair sums](paircheck.py) compare against direct calculations.
* [Solver](custom.py), [Schur assembly](pack.cpp) and [grouped updates](panels.cpp) reduce the cost of the large fits. [Variation](vary.py) uses dual derivatives to change the angles. [Diagnostics](inspect_fit.py) test unpriced degrees. [Repair](polish.py) adjusts probabilities using the least-squares problem on small eigenvalues. [Transfer](rounds.py) writes candidate integer weights.

Here is an example of a search for the first row. Solver builds and settings can affect the search.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
g++ -std=c++17 -O3 -march=native -shared -fPIC -o "$work/panel.so" pack.cpp
PACK="$work/panel.so" EXTRA=0 TOL=6e-8 MAXIT=56 SAVE="$work/trial" python3 custom.py 136 6100 9
python3 rounds.py "$work/trial.npz" "$work/trial.json"
python3 integral.py "$work/trial.json"
python3 variance.py "$work/trial.json"
~~~

The three arguments of the solver are the grid key in [blocks.py](blocks.py), the fixed size and the highest marked-pair degree, with a negative value omitting the two-mark test. EXTRA sets the maximum pair-indexed degree. For degrees 10, 12 and 14 the search used grid 7 at 6300, grid 37 at 5450 and grid 37 at 5100 respectively, with no two-mark test. The cutoffs for the 24-cell used grid 7, size 7000, no two-mark test, EXTRA=14 and TOTAL=16. For the joint comparison use grid 166, size 6050 and two-mark degrees through ten, then verify every degree. For 7100 use grid 7, no two-mark test, EXTRA=16 TOTAL=16 MARGIN=0.25 PIVOT=1e-11 REFINE=2 MAXIT=95 with the panel optimization in panels.cpp. The numerical fit reached its iteration limit. Its rounded table subsequently passed all exact checks. Several initial results had numerical violations and needed repair before the integer checks passed. Neither numerical feasibility nor numerical infeasibility on a particular set of products is an upper bound for the kissing number.
