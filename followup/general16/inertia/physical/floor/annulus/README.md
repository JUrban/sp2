# Near contacts force chords in one open interval

[Three-page proof](oneband.pdf) · [LaTeX](oneband.tex) · [Positive pair](../README.md) · [Numerical comparison](compare.py)

In every finite packing at minimum distance two, let $n_e$ count neighbours through squared distance $4+e$ and $m$ count neighbours with squared distance **strictly** between 9.6 and 12.25. For the average over sites,
$$
     \mathbb E[n_e(n_e-D)]\le K\,\mathbb E[m].
$$

| $e$ | $D$ | $K$ | Required mean $m$ for the pair above |
|---:|---:|---:|---:|
| 0 | 5152 | 28 | >461321 |
| .01 | 5580 | 29 | >353776 |
| .025 | 6370 | 30 | >156858 |

The actual pair measure in this interval is below 117318. In particular, even one degree-eight polynomial can detect something that all the wave tests in the preceding paper miss. The last section also shows how the three-point part of the [current packing bound](../../../../tapered/README.md) detects the data.

Use `python angles.py` to check the geometric theorem with just the standard library. Run `bash verify.sh --pair` for the evaluation and the checks for the pair itself. These also use python-flint.

## What happens if the radii move?

Exploratory only. Start from the [sampled optimization](../search/README.md) before the high precision mass correction, with the same radius grids and planned thinning to .09488. Keep all five weighted constraints and the contact constraint. Impose seven tangents to the quadratic lower requirement in each row. Here are optimized number densities **before thinning**, rounded.

| Constraint added | Density |
|---|---:|
| None | .09494592482 |
| Three interval counts above | .09494592298 |
| Stronger distance-dependent charges at the top of page 2 | .09494560967 |
| 36 contact-angle moments, fixed contact target 6830 | .09489855059 |

The interval constraints move about 345000 units of mass from the endpoint into squared radius 12.236. The stronger charges vanish at both endpoints. Under those constraints the sampled solution puts about 1.48 million and 7.64 million units near 12.208 and 12.222, respectively. Neither variant moves the objective enough to suggest a general density gain.

The last experiment uses a different set of constraints. At exact contact introduce the ordered counts of angles on the contact sphere. Require total mass at least the target minus one per contact, and impose the Gegenbauer tests in degrees 1 through 36. Limit each angular mass by the corresponding chord mass times an estimated bound on the number of common contacts, and limit the mean sharing at contact to 512. The common contact estimates through squared distance eight use an interpolated spherical LP. Above eight they use the integral bound from the centroid. Only atoms are allowed to supply the angular distribution. Contact counts are set to within about .3 of a chosen value after thinning. These additional choices, solver tolerances and sampled tests mean that these are diagnostics. They give no guarantee of a feasible positive pair or a packing bound.

For the three extra rows, using the same environment variables and numerical dependencies as in the earlier search, run

```sh
python compare.py interval 3 /tmp/interval
python compare.py price 3 /tmp/price
python compare.py sphere 6830 /tmp/sphere
```

The third argument names the output file before appending .npz. A further argument adds a refined grid in the chord range. The numerical fit can be ill-conditioned. The sphere run for contact target 6900 gave about .09488022 before thinning, while several larger or smaller targets gave errors in the main LP solver. Do not infer infeasibility from such errors.
