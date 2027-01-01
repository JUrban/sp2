# How much do the four-point polynomial bounds improve in dimension sixteen?

[Paper](fourbounds.pdf) · [LaTeX](fourbounds.tex) · [Small inputs](lift.py) · [47-parameter input](broad.py) · [First log](lift.log) · [Second log](broad.log)

For directions of product at most $1/2$ on the unit sphere in dimension sixteen, consider the pair-indexed four-point bound from [de Laat, Leijenhorst and de Muinck Keizer](https://arxiv.org/abs/2404.18794), program (4.1) with the symmetric sum-of-squares generators of Section 4. We cap the representation size at $d_1$, total degree in the two endpoints at $d_2$ and the degree for certifying the signs at $\delta$.

| $d_1$ | $d_2=\delta$ | Lower limit on the polynomial bound | Upper limit from a two-point polynomial |
|---:|---:|---:|---:|
| 8 | 8 | $60384/7$ | $60384/7$ |
| 10 | 10 | 8364 | 8364 |
| 12 | 12 | 8326 | $<8326.950$ |
| 14 | 14 | 8313 | $<8313.781$ |
| **14** | **16** | **8270** | **$<8313.781$** |
| 16 | 16 | 8270 | $<8313.781$ |

In the bold row we use exactly the cutoffs used for the 24-cell. **Under these restrictions even the best four-point bound cannot improve on our displayed two-point bound by 0.53%.** Compare [the independent 6999 upper bound](../../record/README.md), which uses other conditions and degrees.

The lower limits here concern methods. The underlying data are linear functionals on polynomials, with positivity on specific squares. No realization as a probability distribution is claimed. For the distinct question involving exact polynomial signs, see the [companion paper](../frames.pdf). Higher degrees and different generators remain open. None of these method comparisons is a conclusion about the optimal packing in Euclidean space.

## Verification

Run the following here with standard Python 3.10 or later and assertions enabled.

~~~sh
python3 -ISB lift.py
python3 -ISB broad.py
~~~

Both scripts use [integer moments](law.py), [the construction](mobius.py), [local sign verification](squares.py), [checks of endpoint sums](framecheck.py), [rational descent](../descent.py), [integer Schur complements](../integral.py) and [exact semidefinite elimination](singular.py). The [two-point polynomials](upper.py) have exact rational coefficients. The cutoffs in the table are checked by rational comparisons.

The first script covers all degrees through 14 listed above and an intermediate limit of 8100 at degree 16. The second covers 8270. There are two ways to justify kernel positivity. Proposition 3 uses the construction, while the integer programs check the resulting matrices directly. A [supplementary check](independent.py) also compares the polynomial matrices against direct sums on an eight-point code, and verifies some smaller full matrices without symmetry reduction. Its [log](independent.log) uses the supplementary examples at 8626 and 8363 below.

## How the computation changed

The [initial plan](PLAN.md) was a calculation over the entire space of invariant moments. [Interpolation](symmetric.py), [polynomial tests](moments.py), [implicit solver](implicit.py) and [fit](fit.py) use unrestricted signed weights as coordinates. This parametrizes all truncated moment functionals. An independent [triangle check](faces.py) helps identify weaknesses on lower marginals. The [conversion](convert.py) and [exact replay](certificate.py) give supplementary strict examples at sizes 8626, 8363, 8350 and 8000, see the [log](certificate.log). They can be checked with `python3 -ISB certificate.py`.

The shorter construction starts with sampling with replacement. It adjusts the pair moments in harmonics of degree above half the cutoff and can add certain corrections on triples. After inclusion-exclusion it gives moments on distinct vertices. The square of a pair sum only sees a nonnegative correction. We therefore search within a much smaller space of moments and still arrive at certificates for the continuous program. The [search](affine.py) uses a few coefficients describing these adjustments. It is enough to optimize the matrices on two and three directions as a first pass. Some numerical optima there fail the four-point tests. At size 8270 all matrices pass, with a choice of 8 pair parameters and 39 triple parameters.

The searches use NumPy, SciPy, CVXOPT, Clarabel or CVXPY. Set `PYTHONPATH=..` and use single-threaded BLAS. The following illustrates the small search. Its output can vary with platform and solver.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.. TOL=1e-8 REFINE=2 MAXIT=55 VERIFY=1 python3 affine.py 8270 16 9 3 2
~~~
