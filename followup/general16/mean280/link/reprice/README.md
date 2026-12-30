# Moving past the cutoff

This is a numerical diagnostic for the [two-cutoff theorem](../bands.md).
The [old multipliers](../profile_bands.log) violate all three tests with
equal cutoffs 4.003, 4.005 and 4.008. Rerun the optimization with all three
constraints available for purchase. The observed objective is before
the last radial replacement, with no attempt to certify it.

We add a nonnegative multiple of $K X-T$ for each of the three cutoffs.
In the [universal normalization](../../../../solo16/universal/criterion.md)
the diagonal change is $K/500$ on the indicated interval. The cyclic
kernel on three passing sides decreases by $6/500$, since this is an
ordered triangle count and the kernel sum at the three sites counts an
unordered pair once at each site. In the numerical test we must divide
the latter term by $a^2b$, the two largest weights that were factored
out. Add samples just inside and just outside every cutoff.

| ceilings | sampled density objective | largest price |
|:---|---:|---:|
| [526.94, 528.87, 531.78](bc0.log) | .0224235902 | .0000328 |
| [500, 500, 500](bc1.log) | .0224235763 | .0004695 |
| [10000 control](bc4.log) | .0224235867 | 0 at displayed precision |

Only the first set of new ceilings is of interest as a theorem. The small
increase over the control must be numerical. Even the hypothetical 500
has little effect here. Try a constraint with broader support or several
linked moments. To reproduce, run `bash replay.sh` (same dependencies as
the [tier fit](../../../tier/README.md)). Each solve used about 3 GB
peak RAM in this run.
