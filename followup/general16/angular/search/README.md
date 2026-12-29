# Numerical search for the kissing witnesses

[Proof and replay](../record/README.md) · [Search logs](first.log) · [Second fit](approach.log)

Run the following to reproduce the uncompressed input bytes from each saved floating point fit. Use Python with NumPy and SciPy and a compiler with OpenMP.

~~~sh
bash rebuild.sh
~~~

[Smoke test](smoke.log) also exercises the numerical search for one step on a small mesh when run with the flag `--smoke`. Its last line concerns a trial update on a reduced mesh. All nine certificates are compared before this trial.

## Methods and attribution

Start with [Kravatskiy's published data](../record/kr/upper_bounds/neighbors_16.json.xz) under the [MIT license](../record/kr/LICENSE). The code uses his numerical routines for factoring the dyadic matrices, evaluating the smooth part of the polynomial, differentiating, solving the quadratic programs and converting factors to dyadic blocks. His ideas of alternating maximization with minimax steps, grouping diagonal contributions, adjusting prices to the target population and returning the centers of problematic boxes to the numerical solver are essential here. [Sources and version](../record/kr/README.md).

The new search scans nonuniform grids of inner products with extra samples for hats and nearly touching points. It reuses polynomial pair products across all triples and skips intervals outside the Gram domain. It gathers numerical local maxima, refines them with constrained simplex steps in angles, and forms a first-order model including the 436 prices. There is a trust penalty, a changing set of trial maximizers, and a separate active set for positivity of prices and pair coefficients. After a step it scans again. A negative sampled maximum is insufficient, as shown by the first trial at 7100.

* [First pass](first.log) and [repairs](first2.log) at 7100. Refinement of a diagnostic list of 25,598 cells found a substantial violation near a coplanar triple. The saved repaired fit is [f7099](f7099.npz).
* [Intermediate target of 7070](bridge.log) and [return to 7092](approach.log) with larger steps. This deliberate overreach changed the set of active points.
* [Stabilization](again.log) and [repairs](again2.log) at 7092. Here the diagnostic list had 69,282 cells. The saved fit is [f7091](f7091.npz).

The [search script](search.sh) records the route to the two earlier fits. Numerical trajectories depend on the machine, BLAS, compiler and the order in which cells return from the parallel diagnostics. A new search may require further rounds. Only the exact checks in the sibling directory determine validity. The diagnostic version of the upstream checker in this directory deliberately stops branches at depth 39 to propose sample points and cannot prove a result.
## The 7057 witness

[Second search](rank.sh), starting from a [checkpoint](start7070.npz) at 7070 using [the sharpened positive allowance](../record/rank.md). The first two runs used the saved active cuts to restart with no change of the orientation of the matrix factors and adjusted the target margin according to the predicted residual. The resulting iterates had significant unsampled violations, as can be seen in the last column of [the first run](locked.log) and [the attempt to exclude 7055](rank.log).

The [smaller steps at 7058](rank2.log) produced a trial with negative sampled residuals. The diagnostic subdivision reported 89,549 boxes requiring further work. Local refinement of their centers gave a maximum near 62 in the numerical units of the search. After a [repair](rank3.log) the exact check succeeded. The final [floating point parameters](f7057.npz) are included for the reconstruction check. The diagnostic version of the second verifier is enabled by the SHOW_CELLS environment variable and can never issue a passing result. There is no need to run the search to check the proof.
## The 7044 witness

The [next continuation](continue.sh) uses the same objective and exact allowance as 7057 with [different initial parameters](start7044.npz). The [large steps](continuation.log) at target 7047 gradually moved the main peaks while leaving some severe violations. The [small steps](trial7044.log) at 7045 reduced the numerical maximum. At that stage the diagnostic found 411,230 boxes and local optimization found a violation near 1833. A [three-stage repair](repair7044.log) used new diagnostic boxes at each stage while remembering the earlier offending triples. The resulting [fit](f7044.npz) is sufficient to reconstruct the proof input. Diagnostic counts at depth 39 can remain large even for a valid bound. Only the full verification determines the sign.
## The 7037 witness

Start from [the last large step](start7037.npz) after 900 iterations at target 7027. This intermediate iterate has large violations. Run [the continuation](continue7037.sh) with target 7038 to try to reproduce the fit from there. The [short steps](trial7037.log) gave negative sampled residuals. The diagnostic still found 198342 boxes with a refined maximum near 684. The first correction left a maximum near 27. The second passed, as documented in the [repair log](repair7037.log) and the [finished fit](f7037.npz). Small numerical variations may affect the search. Only the integer proof input is required.

## The 7034 witness

Start from [the saved checkpoint](start7034.npz). This comes from the same large-step search at target 7027 with further updates using a local second derivative estimate. For each degree take the second derivatives of the trial function with respect to a column of the matrix factor, averaged with the preceding active multipliers. In the coordinates used to penalize the column updates, diagonalize this matrix and shrink the trial steps by a factor of $1/\sqrt{1+1.35\max(0,\lambda)}$ on an eigendirection of eigenvalue $\lambda$. This reduces oscillations from changing the factors close to the boundary.

[Continue the search](continue7034.sh) at target 7035. [Short-step log](trial7034.log). The input for the first diagnostic uses step 23, since that had better sampled margin than step 24. From 205661 candidate cells, local optimization finds a maximum of 33.64. One correction leaves about 0.086 on the later diagnostic, the next leaves a fully negative range. [Corrections](repair7034.log) and [saved parameters](f7034.npz). Both exact checks passed. The floating point diagnostics enter neither proof.
## 7032

[Final continuation](continue7032.sh) at target 7033 using the [checkpoint](start7032.npz) after 376 steps of the regularized continuation at target 7027, starting step numbers at zero. Use step 29 in the [short-step log](trial7032.log). After one [repair](repair7032.log) from 207225 candidate cells the [saved parameters](f7032.npz) produce the new certificate. The diagnostic on 202669 remaining cells gave a maximum near −0.469. This last number is exploratory. The exact proofs are the two replays under [7032](../record/7032).
## 7026

[Final continuation](continue7026.sh) at target 7027 from [step 305](start7026.npz) on a longer continuation, also at target 7027. Take step 28 in the [short-step log](trial7026.log). One [repair](repair7026.log) using 309471 diagnostic cells gives the [saved parameters](f7026.npz). On a second list of 113309 cells the largest sampled residual was about −0.583. Neither number is needed for either [exact replay](../record/7026).
## 6999

A first fit at size 7000 stalled above zero. The [extra directions](../tilt/README.md) give additional variables. Keep the active directions, prune the rest, and restart on a smaller list. The [checkpoint](start6999.npz) at step 124 has large violations. The [continuation](continue6999.sh) uses 33 short steps. Take step 30 in the [log](trial6999.log), with a negative predicted maximum near −1.10. The diagnostic left 473218 boxes. The initial local search on them found a positive maximum near 247. One [repair](repair6999.log) gives the [saved fit](f6999.npz). A second diagnostic left 541838 boxes with an estimated maximum near −0.66. The two exact runs [in full degree](../record/6999/full.log) and [with degree reduction](../record/6999/cover.log) separately covered every box.
