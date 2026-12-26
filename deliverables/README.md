# Sphere packing results and files

Start with the [public comparison](comparison/README.md), the [35-page report](sprint-final/sphere-packing-report.pdf) or the [Markdown report](../sprint/REPORT.md). The public comparison was prepared after the report. It checks a newer set of external results.

| File | Contents |
|---|---|
| [Public comparison](comparison/public-comparison.csv) | 90 dimensions, both endpoints, the tighter endpoint, the percentage change and the sources |
| [Final table](sprint-final/results.csv) | 65,530 individual upper bounds for the fraction of space occupied by congruent balls, plus proofs and witnesses |
| [Coefficients](sprint-final/coefficients.csv) | 2,356 intervals extending coverage through dimension 99,999,999. See the [lookup guide](../sprint/rates.md) for all ranges. |
| [Checks](sprint-final/checks.csv) | The 39 recorded verification groups and their Git revisions |
| [Final figure](sprint-final/comparison.png) | Comparison with the first sprint |
| [First sprint](first-sprint/) | Earlier report and data, including the [7D counterexample](first-sprint/counterexample-7D.pdf) |

Read densities as decimal strings. Very small numbers can round to zero in spreadsheets. For paths in the final table start in [sprint/](../sprint/). Paths in the first table start at the repository root.

## Getting the files

The local repository is `/project` on branch `main`. The PDFs, CSVs, figures, notes, code and certificates are in Git. The original workspace also has two single-file exports in `/project/deliverables/`. Copy `packing-results.zip` for the reports and tables, or `packing-history.bundle` for the entire branch including both sprints, the public comparison and the verification inputs. Verify the exports in that directory with `sha256sum -c EXPORTS.sha256`. To restore the latter in a new directory, run `git clone -b main packing-history.bundle sphere-packing`.

To regenerate these files in another location, run the following from the repository root.

~~~sh
git archive --format=zip -o ../packing-results.zip HEAD deliverables
git bundle create ../packing-history.bundle main
~~~

Each of the two sprint directories on the original machine also has a ready-to-copy `sphere-packing.zip` with the source and main replay inputs, and a `sphere-packing.bundle` with the Git history up to that sprint. These two large exports per sprint stay outside Git. Their checksums are recorded alongside the reports. The first snapshot ends at `59c8f90` and the second at `bf82ff2`. Both predate the public comparison.

~~~sh
cd /project/deliverables/sprint-final
sha256sum -c SHA256SUMS
git bundle verify sphere-packing.bundle
~~~

## Replaying from Git

A fresh checkout of the current branch can replay the main checks without downloading either external repository. [replay-inputs.zip](replay-inputs.zip) contains the same 320 external files as the final source ZIP. These are the replay subsets of [Kravatskiy's repository](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82) and [Li's repository](https://github.com/Felpix-Studios/sphere-packing/tree/7c17998e895690854512d486e44a824a00c4ee59). The source ZIP and the original workspace already contain these inputs.

From the root of a fresh checkout, install the [replay dependencies](../sprint/REPRODUCE.md) and run

~~~sh
unzip -nq deliverables/replay-inputs.zip
sha256sum --quiet -c deliverables/INPUTS.sha256
python -B deliverables/comparison/compare.py
python -B sprint/replay.py --scope table
~~~

The last command checks the table assembly. Follow the [full verification guide](../sprint/REPRODUCE.md) to check the individual certificates. The analytic proofs still require mathematical review.
