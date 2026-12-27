# Directed angular comparison

[Paper](directed.pdf) · [LaTeX](directed.tex) · [Initial plan](plan.md) · [Contact theorem and the earlier density comparison](../cone/README.md)

## Result

In dimension sixteen normalize separation to two. Suppose every squared distance strictly below **11.75** between distinct centers is in $\{4,6,8,10\}$. Then the density is at most $\pi^8/(16\cdot8!)$, attained by Barnes–Wall. This allows arbitrary sets of centers subject to the condition. The bound also holds with some sufficiently small positive tolerance. No numerical tolerance is claimed.

This improves the previous 11.80 global condition. The [11.86 local condition](../../solo16/annulus/partners/README.md) has different advantages. The unconditional upper bound is still [much larger](../share/README.md).

The new ingredients are a local comparison on three sets of neighbors and an angular estimate that separates the two directions of each contact line. One may add a polynomial of odd degree because opposite steps cancel its contribution at interior sites. At an end there is only one step, so the odd part changes the cost there. An extra spherical average of radius zero makes the endpoint check much faster where a partner nearly lies on the contact line.

## Check

From this directory use Python 3.11 or later with assertions enabled.

~~~sh
python3 -B replay.py
python3 -B replay.py --primary --tables
~~~

The first runs the standard-library checks. The second runs both implementations, with python-flint and pdftotext installed. Output is compared with the committed logs. For older dependencies add **--earlier**. This passes all options to the [projected partners replay](../cone/replay.py), which also replays earlier computational papers. Those include other conclusions beyond the ones needed here. All changes to the earlier hypotheses are described in the paper. These are internal checks of the finite arithmetic. The mathematical arguments still need independent review.

| Test | Table | Primary | Second |
|---|---|---|---|
| Local shell estimate | [shell](shell.json) | [script](check_shell.py) · [log](shell.log) | [script](shell_cross.py) · [log](shell_cross.log) |
| Low and high costs | [angular](angular.json) | [script](angles.py) · [log](angles.log) | [script](angles_cross.py) · [log](angles_cross.log) |
| Distant terms | [angular](angular.json) | [script](distant.py) · [log](distant.log) | [script](distant_cross.py) · [log](distant_cross.log) |
| Complete progressions | [angular](angular.json) | [script](lines.py) · [log](lines.log) | [script](lines_cross.py) · [log](lines_cross.log) |
| Endpoints | [ends](ends.json) and [angular](angular.json) | [script](endpoints.py) · [log](endpoints.log) | [script](endpoints_cross.py) · [log](endpoints_cross.log) |

## Discovery

The optional numerical searches require NumPy, SciPy, mpmath, python-flint, CVXPY and Clarabel. Use one numerical thread per process. Try the first row and then the angular and endpoint comparisons with

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B find_shell.py trial.json 345 0 0 130 2 420 4 4 5 30 1 25 0
python3 -B find_angles.py trial-angles.json
python3 -B find_ends.py angular.json trial-ends.json
~~~

Each row of [shell.json](shell.json) includes the command arguments after the filename in order. The first six entries give $100X,H$ and the low and high limits on $U,\delta$. The next two specify the degree in the heights and in the projected zonal kernels. The final five specify the mesh count along each height, a numerical safety margin in billionths, a convexity flag, a tangency point for a quadratic in the deficit and an optional adjustment of the endpoint cost in thousandths. Both searches for angular estimates use [find_caps.py](find_caps.py) to get Delsarte polynomials for the four short shells. The first fits the coefficients jointly with endpoint prices. The second refits just the endpoint prices on a finer grid, adds slack and rounds. Numerical reproducibility may depend on the platform and solver versions. Only the exact checks on the final tables are used in the proof.
