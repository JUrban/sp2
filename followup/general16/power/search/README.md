# Searching for mixed angular inequalities

[Exact sufficient condition](../combined.md) · [Earlier finite comparisons](../tests/README.md) · [Audit output](audit.log) · [License](LICENSE)

The functions in [model.py](model.py) implement the cyclic score divided by three. Each row of the input has three angular products followed by the three excess squared radii, with each label opposite its angular product. Normalize scores by multiplying by $(N-1)^2$ and dividing by a positive scale clipped to $[.4,30]$. The scale uses the projected diagonal charge and the sum of the coefficients of the central kernel. This changes neither sign.

[The scanner](sweep.cc) maximizes over sampled labels at every sampled triple of angles with nonnegative Gram determinant up to roundoff. Preparation in [sweep.py](sweep.py) precomputes the coefficients of a quadratic at each projected harmonic degree and the table of pair contributions. After this only a small number of additions is needed per choice of the three radial labels. Use an integer $N$, at most 24 radial knots and fewer than 80 active prices at each angle.

[The optimizer](stable.py) does repeated regularized minimax fits to linearizations in the Gram factors. [The curvature calculation](hess.py) uses the last multipliers to damp the next step along directions of high positive curvature. Initial data come from the [width 1/5 witness](../../mean280/taper/total/search/) or the [experimental width 1/3 fit](../../mean280/taper/cost/wide/). The optimization uses Alexey Kravatskiy's [minimax and basis code](../../angular/record/kr/upper_bounds/), under the included MIT license.

## Smoke test

Run in this directory with NumPy, SciPy, g++ and OpenMP.

~~~sh
bash replay.sh
RUN=1 bash replay.sh
~~~

Both invocations compare the fast sweep with exhaustive evaluation at 7162 feasible rows, test permutation symmetry and compare an analytic derivative with a centered difference. The second then does **four search steps** from the old contact taper, well before convergence. The field labelled size in the final diagnostic is a linear extrapolation in $N$ with the current multipliers held fixed. This is neither a lower nor an upper bound. Large positive values on the new grid despite small or negative predicted residuals are a warning about extrapolating from a fit to a list of points.

All tests here are in floating point. No continuous sign or packing bound is claimed.
