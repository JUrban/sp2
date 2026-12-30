# Sharp results for full layers in dimensions 14–23

Normalize minimum separation to $\sqrt2$. Number density counts centers per unit volume. Center density divides that number by $2^{n/2}$. These results are sharp under the stated hypotheses. **No new unrestricted optimum or record packing is claimed.**

## Principal results

* **14D.** [Arbitrary continuous translates of $D_{13}$ over a line](line14.md) have sharp number density four. Every interval shorter than $1/2$ contains at most four occurrences. Periodic equality forces four layers every half-unit. In an arbitrary packing four such layers exclude even a single extra center in the same short interval. This resolves the common-frame case left by the [earlier moment obstruction](../../local/d13-arbitrary-layers.md). A shorter [covering proof](cover13.md) suffices for four-copy bundles and supplies the one-coordinate loss inequality.
* **15D and 16D.** [Moving each shift independently near the half-grid](perturbations.md) preserves the exact number densities eight and sixteen for $D_{14}$ and $D_{15}$ over a line respectively. The coordinate sup-norm tolerances are $5/112$ and $5/224$. The proof prunes binary configurations using a count of lost pairs and then transfers the resulting cut inequalities to continuous displacements. The [small five-word argument](near13.md) is a separate check on the analogous 14D estimate.
* **16D.** At most [32 independently rotated copies of $D_{16}$](unions16.md) fit together, attaining number density sixteen. A two-shell trigonometric polynomial handles arbitrary orientations. The [covering theorem](covering.md) gives squared radii $7/4$ and $3/2$ for maximal unions of $D_{15}$ and $D_{16}$ respectively. The [15D deep holes](period4.md) form sixteen cubic grids. Every maximal $D_{15}$ union extends to a stack at half-unit spacing in exactly $2^{16}$ ways in fixed coordinates, all repeating after four levels.
* **17D.** [Half-grid translates of $D_{16}^+$](antipodal.md) at arbitrary heights have sharp number density $16\sqrt2$ without requiring maximal bundles. The ingredient is a bound of 32 for antipodal binary codes of length 16 and distance seven.
* **14–23D.** [The full table](layers.md) gives sharp results for independently oriented full layers. The maxima coincide with the workspace lattice lower benchmarks in every row, and with the unrestricted lower benchmarks in 15–17D. The 20D arbitrary-base statement uses the workspace 4D theorem as an external input. [Many nonperiodic sharp examples](equality17.md) occur in dimensions 17 and 18. [Explicit vacancy bounds](vacancies.md) allow incomplete layers as well.

The [December 30 follow-up](../../followup/general16/towers/line/README.md) handles independent rotations of single checkerboards at arbitrary real heights in dimensions 15 and 16. The 14D statement above still has the common-frame assumption. The 16D periodicity result assumes the half-unit grid of heights is full. Upper density alone allows exceptional gaps.

## Verification

Run the following from the workspace root with assertions active. Only the 14D arbitrary-shift certificate needs NumPy, for integer arrays. All other checks use the Python standard library.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for file in sprint/a17/check*.py
do
    taskset -c 13 venv/bin/python "$file" || exit 1
done
```

| Check | What is verified |
|---|---|
| [check_line14.py](check_line14.py) | Scalar inequalities with exact fractions, two weight lists on 817,190 multisets each, all 2,560,000 phase simplices in each of four rows |
| [check_equality.py](check_equality.py) | All 1,710 projected height lists arising in the equality argument |
| [check_cover13.py](check_cover13.py) | Simultaneous rounding for four-copy bundles |
| [check_local.py](check_local.py) | Removal bounds for the three sizes in the perturbation theorem |
| [check13.py](check13.py) | Direct five-word cut witnesses for the alternate small argument |
| [check.py](check.py) | Two integer Gram obstructions in the antipodal code proof |
| [check_vacancies.py](check_vacancies.py) | Seven exact spherical polynomial bounds |

An example run is in [replay.log](replay.log). The remaining arguments are by hand.
