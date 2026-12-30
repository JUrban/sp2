# How much do the new counts help in the unrestricted search?

This is a numerical diagnostic for the [unrestricted density bound](../../../../flat/README.md). No claimed upper bound in this table. It freezes the retained samples of the original optimization, adds several radial samples at each step, and repeats the conic optimization. A multiplier for each extra score subtracts it from the radial test and adds its price to the objective in the original normalization.

Every run includes counts of at most 7031 through squared radius 4.002 and 7161 through 4.01. In the middle four rows the extra hypotheses are **hypothetical**. A triple $(w,b,p)$ in the table means total weight at most $p$ with weight $1-b(s-4)$ through squared radius $4+w$, zero thereafter.

| Run | Extra constraints | Sampled density objective |
|---:|:---|---:|
| 1 | None | 0.0224259502 |
| 6 | 7670 through 4.04 and both proved [step scores](../README.md) | 0.0224235294 |
| 2 | (.024, 2.3, 7170) | 0.0224215652 |
| 5 | (.01, 2.3, 7070), (.024, 2.28, 7130) | 0.0224176964 |
| 3 | (.024, 2.4, 7060), (.05, 2.5, 7150) | 0.0224026564 |
| 4 | (.08, 2.33, 7100), (.2, 2.32, 7180) | 0.0223680159 |

For comparison the verified unrestricted bound without these extra constraints is 0.022428351631302. The new multipliers can be positive but even the optimistic rows here suggest small gains in this family. They leave open what could be obtained with a different global function or with a different use of the shared-neighbor information.

Use the full repository and the solver environment for the [original search](../../../../flat/repeat.sh). Run `bash repeat.sh 1 6` for the first two rows and `bash repeat.sh 2 3 4 5` for the remaining rows. Each stored log gives the final objective and multipliers in the order of the constraints. The repeated fit in row 1 agreed through all digits shown. A global check of the fitted inequalities would require further work.
