# Four short distances in dimension sixteen

Read [the 14-page research draft](twelve.pdf) and [source](twelve.tex). This is a proposed sharp density theorem for packings of unit balls under the hypothesis that every squared distance below 12 between distinct centers lies sufficiently close to an even integer. The tolerance is positive and unspecified. Distances at or above the cutoff are unrestricted. The candidate proof applies to nonperiodic packings. Unrestricted optimality is open.

The earlier [reflection argument](../annulus.pdf) and [first extension](../short/short.pdf) give the Fourier construction and a bound above squared radius 16. Use the revised versions included in this repository. Local estimates come from the [two-shell inequality](../six/six.pdf) and [integrality at squared distance ten](../ten/ten.pdf). The [modular paper](../../modular.pdf) is needed for the equality cases and positive tolerance. The [E8 layer paper](../../layers/layers.pdf) describes examples. The earlier [plan](plan.md) predates the final computations.

## Verification

Run the following command from this directory with Python 3.12. It runs the standard-library arithmetic checks here and in the prerequisite papers on contacts and reflection, and compares outputs with the stored logs.

~~~sh
python -B replay.py
~~~

For the second implementation with python-flint 0.9.0, and a comparison of the five printed coefficient tables with the input data using pdftotext, run

~~~sh
python -B replay.py --primary --tables
~~~

The checks test the numerical inequalities. Both implementations were written in the same research project. The analytic proofs, the reductions and the code still need independent review.

| Tests | Primary | Other implementation |
|---|---|---|
| 4319 contacts, unpaired steps and the modified two-sphere polynomials | [contacts.py](contacts.py) | [contacts_cross.py](contacts_cross.py) |
| Upper bounds on shell sizes | [caps.py](caps.py) | [caps_cross.py](caps_cross.py) |
| Projection and angular inequalities | [flow.py](flow.py) | [flow_cross.py](flow_cross.py) |
| Signed Fourier bounds | [fourier.py](fourier.py) | [fourier_cross.py](fourier_cross.py) |

The two data tables are [caps.json](caps.json) and [flow.json](flow.json). The corrected polynomial of the base paper is in [coefficients.json](../coefficients.json). The two-shell matrix uses [table.json](../six/table.json). The second implementation uses integer and rational operations with elementary functions in [scalar.py](scalar.py).

The optional flag `--search` attempts to regenerate all five numerical tables. The versions used here include NumPy 2.5.5, SciPy 1.18.1, CVXPY 1.10.0, mpmath 1.3.0 and python-flint 0.9.0. Numerical searches can differ across platforms. The verification is independent of those searches.
