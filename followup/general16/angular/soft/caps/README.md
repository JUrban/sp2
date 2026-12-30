# Paying for two distance bands by inverted caps

[Nine-page proof](caps.pdf) · [LaTeX](caps.tex) · [Certificate](bounds.md) · [Plan](plan.md) · [Full annulus](../full/README.md) · [Exact contact version](../../../defect/interpolate/full/even/quad/reverse/README.md)

All distances in this guide are squared. The packing has ordinary minimum separation at least two.

* **Theorem 1** gives the sharp upper density $\pi^8/(16\cdot8!)$ for squared distances in $[4,8]$, $[10,12]$, $[14,18]$, $[20,22]$, $[24,26]$, etc., subject to the following cap test. At any center take the neighbors at distance below six. Each has at most four partners at distance at least fourteen among those neighbors. The earlier theorem for complementary bands excluded the entire interval $(4,6)$.
* **Theorem 2** also permits some larger caps, a range of choices for the distant bands and a weighted test on average. Neither test caps the number of common contacts for a pair in $(6,8)$ or $(10,12)$. In the local example on page one a pair at seven has sixteen common contacts.
* **Lemma 3** is an elementary sharp bound on four projections, in every dimension. Invert all the neighbors in the sphere of radius two. Apply the lemma to four members of the cap in the inverted picture. The two extremal cases have opposite heights $4$ and $\sqrt{10}$ respectively.
* **Equation (5.1)** applies to arbitrary packings. We have no general bound that makes the right side nonpositive. This is a conditional density theorem. It does not improve the unrestricted bound.

## Verification

Run the following in this directory with Python 3.10+, python-flint and NumPy. Only the standard library is needed for the second check. Both are also in the parent directory's [check.sh](../check.sh), along with the earlier checks for the Laplace comparison. The modular kernel identities and analytic sign results are inputs from [reverse.pdf](../../../defect/interpolate/full/even/quad/reverse/reverse.pdf) and [soft.pdf](../full/soft.pdf). There is no dependence on the lattice optimality proof.

~~~sh
set -eo pipefail
python -B check.py | diff -u check.log -
python -ISB independent.py | diff -u independent.log -
~~~

The seven inequalities were checked by expansion and by interpolation, taking 296 and 299 final boxes respectively with different subdivisions. See [check.py](check.py), [independent.py](independent.py) and [the matrices](table.txt). The angular proof uses nine matrices from a numerical search. All entries in the proof are rational. Text extracted from page nine of the PDF agreed with the 135 integers. The search solver is unnecessary for verification.

## Diagnostic on the two profiles

The following numbers are approximate. See [profiles_caps.py](profiles_caps.py) and the [log](profiles_caps.log), using the data, quadrature and caveats of the [earlier diagnostic](../full/README.md). Here $c=24576/5$. Use the square of the mean for the degree-zero contribution to the required cost.

| Profile | Cap excess | Signed cost on (8,10) | Signed cost on (12,14) | Fourier tail from 6 | Right of (5.1) | Required |
|---|---:|---:|---:|---:|---:|---:|
| Flat fit | −1035.41 | 3394.03 | 6938.62 | −398.30 | 8898.94 | 4652.17 |
| Cyclic witness | −1213.99 | 2003.34 | 3625.83 | −242.07 | 4173.12 | 221.35 |

On the flat profile the largest single costs are about 5419 near 12.472 and 2300 near 8.5, both with two contacts. The earlier angular function made both contributions negative at the expense of charging pairs near 6.4. The estimates shift costs between bands. The evidence does not justify treating long chords as the only obstacle.
