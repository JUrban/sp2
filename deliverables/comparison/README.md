# Which bounds improved on public results?

**26 December 2026.** The sprint gives smaller upper bounds for arbitrary packings in **79 of 90** open dimensions from 5 through 96 compared with the public tables checked here. The largest relative change is in 16D. These are working proofs with computational checks. Exact optimal densities remain open in all 90 cases. This comparison cannot establish priority over every other paper or repository.

[All 90 comparisons](public-comparison.csv) · [Calculation](compare.py) · [Check output](check.log) · [Sprint report](../../sprint/REPORT.md)

## Finite dimensions

An upper bound limits the fraction of space that any packing can occupy. A smaller value tightens this limit. No construction at the new upper bound is implied. The comparisons use ordinary volume fraction throughout.

| Dimension | Public upper bound | Sprint upper bound | Relative decrease |
|---:|---:|---:|---:|
| 5 | 0.504437298798732 | 0.504159633315426 | 0.0550% |
| 7 | 0.316373915453256 | 0.316145076917318 | 0.0723% |
| 9 | 0.19086870306497 | 0.18761974898640 | 1.7022% |
| 10 | 0.14300690695111 | 0.13870888553164 | 3.0055% |
| 14 | 0.044617491034291 | 0.042696740930665 | 4.3049% |
| 15 | 0.03342540666095 | 0.031660613446898 | 5.2798% |
| 16 | 0.024777733677955 | 0.023275950043737 | 6.0610% |
| 96 | 6.6967238232496e-15 | 6.695637479965450e-15 | 0.0162% |

* **Through 48D** the sprint improves 31 of 42 entries. The public bounds are tighter in dimensions 26, 32–36 and 41–45. We exclude the solved dimensions 8 and 24. [Henry Cohn's unrestricted table](https://cohn.mit.edu/sphere-packing/) agreed with the 42 public values to its displayed precision on 26 December.
* **49D through 96D** the sprint improves 48 of 48 entries. Some differences are small. The CSV keeps both endpoints as decimal strings and computes the change as $100(1-U_{\rm sprint}/U_{\rm public})$ using exact rational arithmetic, rounded down to eight decimal places. Negative changes favor the public result.
* **Above 96D** the sprint includes further theorems and certificates. We did not make an equivalent dimension-by-dimension comparison with public tables. The 4,090 improvements in the report refer to the first sprint's results at `59c8f90`.

The public comparison uses A. Kravatskiy's [contact layer bounds](https://github.com/alexlegeartis/SpherePackings/blob/f9bbca3fdd4734ee73628494690a8cec1e111622/research/contact_layers_20261225/BOUNDS.md), the 36 later [weighted neighbor updates](https://github.com/alexlegeartis/SpherePackings/blob/f9bbca3fdd4734ee73628494690a8cec1e111622/research/weighted_stars_20261225/BOUNDS.md), and the [two-shell table](https://github.com/alexlegeartis/SpherePackings/blob/f9bbca3fdd4734ee73628494690a8cec1e111622/research/two_shells_20261225/BOUNDS.md) with its retained [51D bound](https://github.com/alexlegeartis/SpherePackings/blob/f9bbca3fdd4734ee73628494690a8cec1e111622/NUMERICAL_BENCHMARKS49_96.md). The revision `f9bbca3` is newer than the one used for the verification inputs. Each CSV row links to the public source and gives a path relative to [sprint/](../../sprint/) for the new proof.

### A closer look at dimension 16

The [proof](../../sprint/a19/bv3/README.md) weights nearby centers by distance and combines an average neighbor estimate with angular and radial inequalities. The same [certificate](../../sprint/a19/bv3/certificates/d16.json) passed [one checker](original16.log) and [a separately implemented checker](independent16.log) on a fresh extraction of the final source ZIP. The second enclosed the numerical expression for the upper bound in $0.023275950043736222005\pm1.63\cdot10^{-22}$. The interval describes the precision of the certificate calculation. The gap to the true optimum remains unknown.

## Exponential rate

A strict asymptotic improvement over the Cohn–Elkies rate was already known. The original report missed a quantitative predecessor. See [Zubrilina, Theorem 1 and footnote 1](https://arxiv.org/pdf/2612.31342#page=1) and the [four-point result](https://github.com/AstroNinja389/cohn-elkies-plus/blob/b784f62ca75b53d1d4da0397a1aae2e1d1256553/README.md). The latter gives an asymptotic upper bound of $\sqrt{e/(2\pi)}\exp(-2.15\cdot10^{-11})$ on $\limsup_n\Delta_n^{1/n}$, corresponding to a base-two decay exponent of about $0.604400544322696$.

Our [contour argument](../../sprint/lead/adaptive/near.md) gives $\Delta_n < 2^{-0.604402888n}$ for every integer $n\ge10^{18}$. A larger exponent is stronger. This improves the cited explicit constant if the analytic argument stands. The [numerical checks](../../sprint/lead/adaptive/rate_check.py) verify constants in the proof. Independent mathematical review of the derivation is still needed.

## Reproduction

Use the [checkout instructions](../README.md) and a Python environment with python-flint. Run from the repository root.

~~~sh
python -B deliverables/comparison/compare.py
python -B sprint/a19/bv3/strong_verifier.py 16
python -B sprint/a28/bv3/packing.py 16
python -B sprint/lead/adaptive/rate_check.py
~~~

The first command reproduces the comparison offline using the saved public column. Add `--fetch` to re-read the five pinned files, verify their SHA-256 digests and compare the regenerated CSV byte for byte. Add `--cohn` to check the live MIT table, which may change after this comparison. The script compares the stated public endpoints and rates. It does not reprove the external results.
