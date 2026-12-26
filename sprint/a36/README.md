# Weighted representation graphs for sphere packing

**Construction.** Use two-row graph solutions from [the graph proof](../lead/paths/README.md), separate angular multipliers for different residual harmonic degrees, and a logarithmic annular weight. The [direct scalar proof](direct.md) and [radial estimates](radial.md) establish the resulting upper bounds for arbitrary congruent ball packings. They require only standard scalar spherical harmonic facts and the recorded finite checks. No sharpness or priority claim is intended.

The first 1,072 strict bounds, covering dimensions 279 through 1350, are in [modal.csv](modal.csv). Every one improves the corresponding [a06 angular bound](../a06/certificates.csv). The [singleton replay](modal.log) verifies them individually by interval arithmetic. In the higher-dimensional calculation a small group of consecutive dimensions can reuse a positive definite polynomial by restriction, with a different mean and radial test in each dimension.

## Why this construction

The matrix overlap in the graph method has a scalar on each irreducible representation of the rotations fixing both points. The resulting sum of squares admits an explicit [downward recursion](kernels.md). The last index starts at an ordinary Gegenbauer polynomial in a shifted dimension. This gives both fast local evaluation and a way to perturb the scalar polynomial. Applying independent nonnegative angular multipliers to the squares changes the ratio of the diagonal value to the constant spherical coefficient. We certify every coefficient of the resulting polynomial directly. For groups of nearby dimensions we constrain the multipliers to depend polynomially on the normalized Laplace eigenvalue of the residual degree.

The radial transfer treats the weighted angular density as a trigonometric polynomial, bounds the tail of its local Taylor expansion by its Fourier coefficient bound, and reduces the sign condition to two scalar checks. Cutting off the weight near the center permits even the angles above a cosine of $1/2$ preferred by the graph.

## Ancillary graph estimates

The separate [graph pilot](certificates.csv) covers 3600 through 4096 without multipliers. This uses the representation input explicitly, as explained in [kernels.md](kernels.md). It serves as a direct comparison. The [angular audit](audit.log) checks ten supports by reconstructing the monomial polynomial from all its Gegenbauer coefficients, checking the integral and diagonal identities and comparing Taylor coefficients to direct differentiation. The smallest five samples also use a separate tridiagonal rotation recurrence.

## Replay

Run from the root using the existing Python environment. The proof calculations use python-flint. Numerical searches also need SciPy and NumPy.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 9 venv/bin/python sprint/a36/modal.py
taskset -c 9 venv/bin/python sprint/a36/batch.py
taskset -c 9 venv/bin/python sprint/a36/compare.py
~~~

For the auxiliary results use the following commands.

~~~sh
taskset -c 9 venv/bin/python sprint/a36/table.py
taskset -c 9 venv/bin/python sprint/a36/audit.py
~~~

The grouped checks are deliberately separate from the searches. [optimize.py](optimize.py) solves small multiplier LPs and [common.py](common.py) fits a shared coefficient array to a sample of graphs. Neither is used in verification. [sweep_modal.py](sweep_modal.py) and [sweep_batch.py](sweep_batch.py) propose supports and verify their final outputs. For the shared searches the fitted coefficients were rounded and the constant raised by 0.014 before direct verification. The graph-only pilot verifier uses the smaller local recurrence.

### Repeating the searches

These steps are optional. Changes to optimizer versions can change the proposed polynomials. The Python verifier always checks the final values. Use paths distinct from the committed certificates.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 9 venv/bin/python sprint/a36/sweep_modal.py 200 1350 sprint/a36/modal-new.csv
taskset -c 9 venv/bin/python sprint/a36/common.py 1352 1577 1789 2000 2305 2564 2816 3043 3281 3577 3820 4096
taskset -c 9 venv/bin/python sprint/a36/sweep_batch.py 2699 4096 sprint/a36/upper-new.csv 3 high wide linear mild one
taskset -c 9 venv/bin/python sprint/a36/sweep_batch.py 1351 2698 sprint/a36/lower-new.csv 3 wide linear mild one
taskset -c 9 venv/bin/python sprint/a36/table.py 3600 4096 sprint/a36/pilot-new.csv
~~~

The three LPs printed by **common.py** use the whole sample, its first half and its second half. We used the first and third solutions for the arrays named **wide** and **high**. In each array add 0.014 to the top left entry and round each entry to eight decimal places. The grouped sweep directly reads the resulting [shared arrays](coefficients.py) and checks each attempted formula in the indicated order, taking the first one passing every test. Groups are listed in descending dimension order. Concatenate the two new tables in the order shown, keeping only the first header.
