# Searching for mixed angular inequalities

[Exact sufficient condition](../combined.md) · [Earlier finite comparisons](../tests/README.md) · [Audit output](audit.log) · [License](LICENSE)

The functions in [model.py](model.py) implement the cyclic score divided by three. Each row of the input has three angular products followed by the three excess squared radii, with each label opposite its angular product. Normalize scores by multiplying by $(N-1)^2$ and dividing by a positive scale clipped to $[.4,30]$. The scale uses the projected diagonal charge and the sum of the coefficients of the central kernel. This changes neither sign.

[The scanner](sweep.cc) maximizes over sampled labels at every sampled triple of angles with nonnegative Gram determinant up to roundoff. Preparation in [sweep.py](sweep.py) precomputes the twelve coefficients described in the [sufficient condition](../combined.md) at each projected harmonic degree, and the table of pair contributions. After this only a small number of additions is needed per choice of the three radial labels. Use an integer $N$, at most 24 radial knots and fewer than 80 active prices at each angle.

[The optimizer](stable.py) does repeated regularized minimax fits to linearizations in the Gram factors. [The curvature calculation](hess.py) uses the last multipliers to damp the next step along directions of high positive curvature. Initial data come from the [width 1/5 witness](../../mean280/taper/total/search/) or the [experimental width 1/3 fit](../../mean280/taper/cost/wide/). [The numerical solver](speed.py) adapts the predictor-corrector iterations of Alexey Kravatskiy's [minimax code](../../angular/record/kr/upper_bounds/refine_9.py), also using his basis, under the included MIT license.

## Smoke test

Run in this directory with NumPy, SciPy, g++ and OpenMP.

~~~sh
bash replay.sh
RUN=1 bash replay.sh
~~~

Both invocations compare the fast sweep with exhaustive evaluation at 7162 feasible rows, test permutation symmetry and compare an analytic derivative with a centered difference. The second then does **four search steps** from the old contact taper, well before convergence. The field labelled size in the final diagnostic is a linear extrapolation in $N$ with the current multipliers held fixed. This is neither a lower nor an upper bound. Large positive values on the new grid despite small or negative predicted residuals are a warning about extrapolating from a fit to a list of points.

All tests here are in floating point. No continuous sign or packing bound is claimed.
## Numerical parameters

Use WIDTH and POWER for $h,p$ in $(1-x/h)^p$. The basic RB=1 takes $r(x)=x/h$. BS is a comma-separated list of additional slopes. Each coefficient of a central harmonic is initially a sum of nonnegative multiples of $(1+s r(x))(1+s r(y))$. Use BF to increase the optimization rate for these coefficients, BC to control the rates for steep slopes, FS for all three extra blocks of the projected factors and LEAF and INTER to change the last two relative to the first. Keep RANK no greater than the number of columns retained. D is the number of projected degrees to adjust.

With SHAPE=1 in central degree $d$ multiply each function of a label by $(1+x/4)^{d/2}$ after changing its affine slope to preserve both endpoints at zero and the excess specified by ANCHOR. For other positive SHAPE use that power of the multiplier. Negative SHAPE uses $(1-\min(x/h,.82))^{d\,\mathrm{SHAPE}/7}$ in its place. The chosen environment governs evaluations even on reading an older file, so keep it fixed to continue a search unchanged. The two audit runs cover both constant and solid harmonic scaling. They include opposite changes to the order of the three angles and labels, and nonzero coefficients at all three new blocks.
