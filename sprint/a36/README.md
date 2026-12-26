# Weighted representation graphs for sphere packing

The [table](bounds.csv) gives **3,818 strict upper bounds** on the occupied fraction of arbitrary equal-ball packings, covering every dimension from 279 through 4096. At dimension 4096 the density is below **$4.3520933622217\times10^{-728}$**.

The construction uses two-row graph solutions from [the graph proof](../lead/paths/README.md), separate angular multipliers for different residual harmonic degrees, and a logarithmic annular weight. The [direct scalar proof](direct.md) and [radial estimates](radial.md) require only standard scalar spherical harmonic facts and the recorded finite checks. No sharpness or priority claim is intended.

## Comparisons

The following ratios compare [printed upper decimals](compare.log). Each interval includes its endpoints. The comparison to [a35](compare_a35.log) uses its [radial blocks](../a35/radial_blocks.jsonl) at commit 00d89dd.

| Dimensions | Comparator | Every ratio below |
|---|---|---:|
| 279–4096 | [a06](../a06/certificates.csv) | 0.991 |
| 500–4096 | a06 | 0.877 |
| 2000–4096 | a06 | 0.471 |
| 3000–4096 | a06 | 0.184 |
| 4000–4096 | a06 | 0.045 |
| 2000–4096 | [lead graph](../lead/paths/blocks.csv) | 0.415 |
| 3000–4096 | a35 radial blocks | 0.704 |
| 3600–4096 | [graph pilot without multipliers](certificates.csv) | 0.652 |

These are comparisons to specified constructions. For example, [a18](../a18/results.csv) gives a stronger bound at 279.

## Witnesses

The first 1,072 strict bounds, covering dimensions 279 through 1350, are in [modal.csv](modal.csv). The [singleton replay](modal.log) verifies them individually by interval arithmetic. The remaining 2,746 are in [batches.csv](batches.csv). We verify a polynomial in the highest dimension of each group, then restrict to the lower dimensions with a different mean and radial test in each. The 916 grouped witnesses use four formulas, all with nonconstant multipliers. Each witness passed the direct checks during generation. A [short replay](sample.log) checks selected groups from the serialized file, including the first and last occurrence of each formula.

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

The following commands give the short replay, optional comparison against a35 (which requires its dependencies) and auxiliary checks.

~~~sh
taskset -c 9 venv/bin/python sprint/a36/sample.py
taskset -c 9 venv/bin/python sprint/a36/compare_a35.py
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
taskset -c 9 venv/bin/python sprint/a36/sample.py
taskset -c 9 venv/bin/python sprint/a36/compare_a35.py
taskset -c 9 venv/bin/python sprint/a36/refine.py sprint/a36/lower-new.csv sprint/a36/refined-new.csv
taskset -c 9 venv/bin/python sprint/a36/table.py 3600 4096 sprint/a36/pilot-new.csv
~~~

The three LPs printed by **common.py** use the whole sample, its first half and its second half. We used the first and third solutions for the arrays named **wide** and **high**. In each array add 0.014 to the top left entry and round each entry to eight decimal places. The grouped sweep directly reads the resulting [shared arrays](coefficients.py) and checks each attempted formula in the indicated order, taking the first one passing every test. In 19 of the lower groups only the constant multiplier passed on the first support. [refine.py](refine.py) replaces each of these with a nearby support that passes for a nonconstant multiplier. Concatenate **upper-new.csv** and **refined-new.csv** in that order, keeping only the first header.
