# Unequal shell data in dimension sixteen

**[Eight-page proof](mixed.pdf)** · [Source](mixed.tex) · [Gaussian generating functions](../pole.pdf) · [Plan](plan.md) · [Residues](continue.md)

**[Extension to every positive dimension divisible by four and to angular modes](even/README.md)**

## Result

Let $f$ be a radial Schwartz function on $\mathbb R^{16}$. The following three lists give a complete set of independent data.

| Side | Squared radius | Sample |
| --- | --- | --- |
| Physical | $2,4,6,\ldots$ | value |
| Fourier | $2,3,4,\ldots$ | value |
| Fourier | $2,3,4,\ldots$ | derivative in squared radius |

Prescribe any three rapidly decreasing sequences. **There is exactly one such function**, with a series converging in every Schwartz seminorm. With just the actual positive shells of Barnes–Wall and its reciprocal, the first physical entry at squared radius two is absent. The null space is then exactly one-dimensional. Normalizing at zero forces the [original modular function](../../../../solo16/modular.pdf), including its sign changes on $(6,8),(10,12),\ldots$ in squared radius. This proves a uniqueness assertion about the auxiliary function. The unrestricted packing problem remains open.

The extra entries $f(0),\widehat f(0),\widehat f(1)$ are determined by Poisson summation on three lattices. These three identities generate every continuous linear identity on the enlarged sample list. The [contact kernel](../pole.pdf#page=8) coincides with $120 A_1-A_2$ in this basis.

## Where to check the proof

The companion paper gives the generating functions on positive real Gaussian parameters. Here the complex continuation is central. The degree-one modular function identifies a family of rational semicircles and vertical lines. On crossing one of them the straight integral needs a Gaussian correction. Sections 3–5 control the corrections, the tails after two subtractions and the part close to a pole. Section 6 proves the resulting coefficients have just polynomial growth. Section 7 checks convergence and interpolation in both directions. The geometric inputs for the last corollary are not needed for reconstruction.

The [interpolation theorem of Cohn, Kumar, Miller, Radchenko and Viazovska](https://arxiv.org/abs/1902.05438) in dimensions eight and twenty-four uses values and derivatives on both sides at the same radii. The data above are different. This draft and the dependencies need independent review, including a literature check.

## Tests

Use Python with assertions enabled. The proof does not depend on these calculations. Run in Bash from here, with mpmath, NumPy and SciPy for the second check.

~~~sh
set -eo pipefail
python -ISB low.py | diff -u low.log -
python -B continue.py
~~~

* [Low samples](low.py) · [Log](low.log). Exact integral power series for the first 80 physical columns and 79 reciprocal value columns. Compare theta expansions with all three Poisson formulas, using a direct enumeration of the extended Hamming code. An earlier diagnostic expected the transform of the derivative kernel to vanish at one. The correct value is 2048 by the third identity or by the Gaussian multiplier at one. The mistaken extra check was fixed.
* [Continuation](continue.py) · [Log](continue.log). Directly evaluate the corrected integral at nine squared frequencies for nine nonreal parameters and their shifts. Compare the weight-eight law and the second-difference law. Each order of integration tests 101 crossings with multiplicity, including 71 nonzero residues. The logs show the maximum absolute discrepancy divided at each parameter by one plus the largest absolute value there. Floating-point details can vary. The transformations of the logarithm are also checked separately using the Jacobi products and the Euclidean algorithm.
