# A weighted contact inequality in dimension sixteen

[Ten-page proof](soft.pdf) · [LaTeX](soft.tex) · [Earlier inequalities](../flux/README.md) · [One center](../README.md)

All distances in this note are squared. The packing has minimum separation at least two in ordinary distance. For a neighbor at $4\le s<6$ put $W(s)=128(6-s)(8-s)/s^5$ and $\ell(s)=(6-s)/2$. For sites $p,q$ at $d\ge6$ let $m$ be the sum of the products of $\ell$ over their shared neighbors. Put $X=4-d/2$ and $R(d)=(X+4)^2X(X^2-1)(X^2-4)/46080$.

* **Theorem 1** bounds the mean per site of the sum of $W(s)+(s-4)(6-s)/320$ by $4320$ plus the mean per site of the sum of $mR(d)$ on $(6,8)$ and $(10,12)$. This holds in every packing with a boundary allowance in a ball. A single site can already have $4320+216$ units of $W$ by the construction in [annulus.pdf](../annulus.pdf).
* **Lemma 4** compares $W$ with the contact cost from [reverse.pdf](../../../defect/interpolate/full/even/quad/reverse/reverse.pdf) throughout the annulus. Use the distribution of a sum of exponentials to majorize the Laplace transform. Equation (5.1) is the result for density with the full costs retained, including all distances beyond the annulus.
* **Theorem 2** gives the sharp density bound when squared distances are outside $(10,12),(14,16),\ldots$ and shared neighbor counts on $(6,8)$ meet the mean test (1.5). No assumption is made directly on the distances below six. We do not know how to remove the two hypotheses. At periodic equality all squared distances are even.

## Verification

Run the following from the parent directory for this paper and the two earlier papers. Use Python 3.10+, python-flint and NumPy.

~~~sh
bash check.sh
~~~

* For the angular inequality the inputs are [the eight matrices](table.txt) and the formulas in the paper. [check.py](check.py) uses polynomial expansion and [independent.py](independent.py) uses exact interpolation with only the Python standard library. The angular inequality has no modular dependency.
* For the Laplace comparison run [laplace.py](laplace.py). For the allowance on chords run [switch.py](switch.py). Both use the monotonicity of the seeds proved in [shared.pdf](../../../defect/interpolate/full/even/quad/reverse/pay/shared.pdf) and the theta identities and analytic inputs referenced there. Both are repeated with a different mesh and theta evaluation.

## Diagnostic on the saved profiles

This is exploratory, using the [same normalizations](../README.md) as the initial profiles and [costs.py](costs.py). Additional dependencies are SciPy and mpmath. [Run log](costs.log). All figures are approximate.

| Profile | Sum of $W$ | Sum of $G_C$ from 6 on | Required signed triangle cost | Available signed cost | Positive cost 6 to 8 | Positive cost 10 to 12 |
|---|---:|---:|---:|---:|---:|---:|
| Flat fit | 7312.60 | −398.30 | 5065.40 | 5065.66 | 8801.64 | 989.91 |
| Cyclic witness | 4846.08 | −242.07 | 590.14 | 1786.81 | 3565.20 | 905.72 |
| All-radii witness | 4877.56 | −291.44 | 627.33 | — | — | — |

The third column of numbers uses (3.1), with the square of the mean for the degree-zero term. The replacement is necessary for packing averages by Jensen. The available column uses the signed sum of the full angular kernel. The last two columns replace it by the upper bounds of (1.2). No conclusion on optimal density follows by treating any of these measures as a packing.

In the flat fit, three triangles with two exact contacts and opposite chord near 6.4 contribute about 8342 of the 8802. This suggests returning to the contact sphere to control these triangles. The small excess of available over required signed cost is not numerically robust. For example, the ordered sum of $\ell\ell$ over pairs of different neighbors in this fit falls about 413 short of the necessary Jensen lower bound of 53,497,253. The fit also exceeds the 6999 contact bound. The cyclic and all-radii profiles were constructed for different relaxations. For the latter we have not inserted any symmetric triangle measure.
