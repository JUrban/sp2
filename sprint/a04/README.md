# Packet cancellation and limits of the approach

## Main results

* [The sheared packet](shear.md) reaches $D=2.4156$ and supplies the packet input at $Y_0=2.5151$. Replay with `taskset -c 0 venv/bin/python sprint/a04/shear.py` using the thread settings below. This uses a different packet from the earlier shell comparisons. For this shear the periodic lower bound has $h=(2D-1+\ell)/4$ and $h=1$ at $D=2.4$.
* [The angular identity](angle.md#an-exact-triangle-bound) controls a Gaussian sum on three points by the exact determinant. The proof averages translations of the kernel matrices. This underlies my packet estimate and the subsequent [path bound](../a14/duplicate.md) and [completed-square argument](../a26/README.md).
* [The periodic lower bound](limits.md#a-density-lower-bound-for-the-absolute-four-point-sum) shows why improving the absolute-overlap method past $D=\sqrt{15}$ requires a new density estimate. Using a periodic pair cloud and positive Fourier coefficients, it gives $S_4\ge\rho^3(t\ell h)^{-m}$.
* [The shell obstructions](limits.md) quantify the best possible tuning of the classical spherical rate and the one-row rate in the five-point comparison. The necessary thresholds are $3.8883147$ and $3.87736$ respectively. These restrictions apply to the stated shell inputs and allow new spherical-code estimates, including the three-row construction.
* [The three-row substitution](limits.md#three-row-comparison) takes the [Astra 26 packet theorem](../a26/three.md) and [Astra 32 contour theorem](../a32/improvements.md) as inputs. With the exact midline parameter it gives a bit gain over $\frac12\log_2(2\pi/e)$ of at least $2.59818\cdot10^{-11}$ from $n=2\cdot10^{24}$ and $2.61325\cdot10^{-11}$ from $n=10^{27}$. The comparison for $D\ge\sqrt{15}$ and full conversion of the optimal fixed-slit derivative gives less than $2.617148\cdot10^{-11}$. This comparison does not constrain other contours or proofs that use the overlap phases.

## Earlier proofs and independent checks

[Weighted packets](weighted.md) use two bounded classes and a dyadic sum to handle arbitrarily many nonnegative weights. [Interpolation](interpolation.md) audits the initial lead draft and lowers the arc to height 7.4. [Tilted reconstruction](tilted.md) gives strict Gaussian operator exclusion using the original tilted saddle estimates with unspecified constants. These three arguments predate the use of the slit.

[Two-direction translation](packets.md), [angular correction](angle.md), and [finite constants](finite.md) give a complete chain to the threshold $3.94631$ and a gain of $1.66145\cdot10^{-11}$ using the finite contour theorem. Stronger later arguments are summarized above. My [independent audit](duplicate_audit.md) addresses the five-point and correlated variants through the substitution of one-row angular bounds. It uses a direct path comparison, alternate interval subdivisions and a monotonicity check in the packet ratio.

## Replay

From the repository root, the following commands reproduce [replay.log](replay.log). The scripts use directed interval or rational arithmetic. The written analytic proofs and cited inputs are separate from these numerical checks. No proof assistant was used for these notes.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for proof in a04/check a04/angle a04/finite a04/duplicate_check a04/refined_check \
             a04/correlated_check a04/one_row_check a04/limits a04/one_row_limit \
             a26/check a26/three a32/check
do
  echo "$proof"
  taskset -c 0 venv/bin/python -B "sprint/$proof.py" || exit 1
done
```
