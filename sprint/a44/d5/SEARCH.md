# Searching for the D5 witnesses

The [proof](README.md) reads rational witnesses directly. These optional numerical searches require NumPy, SciPy and Clarabel. From this directory use a Python environment containing those libraries and python-flint.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python graphfit.py
python fit.py radial-trial.json
python search.py both45.json angular-trial.json --rounds 18 --rank 9
python -c 'from angular import Q,check,here; check(here/"angular-trial.json",45,2,Q(12,1000),4040)'
~~~

Choose fresh output paths. The final command is an exact test of the angular trial at a proposed tolerance and gain. Numerical results can vary with platform and solver versions. Only the exact tests certify candidates.

## Cliques and radial constraints

[graphfit.py](graphfit.py) searches over nonnegative harmonic coefficients through degree nine. In each dimension it maximizes $Nc-f(1)$ for an effective size $N$, with $c$ the constant harmonic coefficient. The sizes are 45, 14.4 and 6.6. Constrain the sign up to the lower threshold on a grid, constrain the value at the ideal edge and constrain the derivative on another grid. The trial leaves a margin of $3\cdot10^{-6}$ before rounding to $10^{-7}$. The three rows reproduced exactly here.

[fit.py](fit.py) takes the partition, prices, degrees and mark types from [marked.json](marked.json) and discards all the fitted coefficients. Write $A_l=L_lL_l^T$ and use variables $x_l$ with $c_l=L_l x_l/1000$. This makes each quadratic penalty in millionths equal to $\|x_l\|^2/2$, up to the linear and constant terms at degree zero. Restricting the bivariate Bernstein coefficients gives linear inequality constraints. A margin of 0.007 millionths accommodates rounding. The run here reproduced all 68 rows and verified each row by the exact tests.

## Angular constraints

There are two distinct limitations at 45 near directions. The pair prices are small near the regular contact angle. Also a free auxiliary three-point test must have positive semidefinite coefficients in each harmonic degree. In the case with no middle neighbor, replacing that constraint by positivity **after adding the first two Li layers** allows a much larger gain. The [signed test](METHOD.md) gives the precise normalization. The wider angular trial trades some gain for the inclusion of one or two marks.

[search.py](search.py) refines a supplied witness, using the active eigenspaces of the corrected matrices. In one block write $D=F+10^6\sum_j C_j B_j C_j^T$. For orthonormal columns $U$ consisting of eigenvectors with selected positive eigenvalues $\lambda_i$, the search replaces $F$ by $F+UAU^T$ and constrains
$$
 A+\operatorname{diag}(\min(0.98\lambda_i,1000))\succeq 0 .
$$
This keeps $D+UAU^T$ positive semidefinite in exact arithmetic. Tuning the original individual eigenvalue weights alone would limit $A$ to diagonal matrices. The new off-diagonal entries change the angular polynomial while keeping the PSD constraint small. Repeating from the resulting witness lets the selected subspace change.

The solver maximizes the sampled gain before the tolerance deduction, with a small quadratic penalty. A scan on the sorted Gram domain followed by local coordinate ascent proposes new constraints. Tiny diagonal shifts and rounding give a candidate. Use `--wide` when refining [wide45.json](wide45.json). The example above returned an angular gain above 4040 after exact verification here. Its role is to show a refinement step. The proof uses the archived [both45.json](both45.json), as the next two-mark cases already constrain the uniform bound to roughly 5022 with these prices.
