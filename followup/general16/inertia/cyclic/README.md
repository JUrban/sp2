# Can cyclic comparison leave only one negative direction?

**Yes.** [Five-page proof](cyclic.pdf) · [LaTeX](cyclic.tex) · [Exact check](verify.py) · [Independent check on the change of variables](direct.py)

Start from a triangle with squared lengths $s,t,u$. Write a real symmetric kernel of two displacements as a polynomial in these lengths times $\exp(-\alpha(s+t+u)/\sqrt3)$ for any $\alpha>0$. Require that the sum of the kernel over the three choices of centre be zero on every triangle.

* In dimension sixteen every nonzero such kernel of polynomial degree through three has at least **sixteen** negative eigenvalues. The linear case of the right sign has seventeen.
* A specific polynomial of degree **four** gives exactly **one** negative eigenvalue. Adding a multiple of the rank-one Gaussian projection makes the kernel positive and controls all Hermite degrees simultaneously. The proof covers the infinite tail by polynomials of degree eight with positive shifted coefficients and rules out the smaller degrees by five explicit vectors.
* For every finite weighted point set the result bounds all Hermite moments of the displacement vectors averaged over centres, including the linear fields, by the mean square of the centred heat sum. See Corollary 2. It also works on periodic point sets, both spatially and on reciprocal vectors weighted by their waves evaluated at the sites.

Only the cyclic kernel problem is solved here. There is no density improvement yet. In particular this still uses positive moments of triples, a class of information which [has serious limitations](../../uniqueness/cyclic/README.md).

To check the arithmetic from here run

```sh
python -B verify.py | diff -u verify.log -
python -B direct.py
```

Use Python 3.10 or later with SymPy, tested with Python 3.12 and SymPy 1.14. Both programs use exact arithmetic. The first takes Section 3's formula and the seven integers in (4.1) as input. The second starts in the physical variables with $4\alpha=1$, applies both Gaussian covariance operations, checks cyclicity, and compares the resulting coefficients to the normal polynomial. No optimization software is needed. The numerical search that led to the construction has no role in the proof.
