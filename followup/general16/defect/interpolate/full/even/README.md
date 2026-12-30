# An index formula for mixed Fourier interpolation

**[Ten-page proof](indexshell.pdf)** · [Source](indexshell.tex) · [Earlier 16D proof](../mixed.pdf) · [Gaussian family](../../pole.pdf) · [Angular plan](plan.md) · [Weights](all.md) · [Moment calculation](exchange.md)

**[Application to quadratic weights, positive matrix kernels and displacement bounds](quad/README.md)**

## Result

Let $d$ be a positive multiple of four. Sample a radial Schwartz function on $\mathbb R^d$ at squared radii $2n$ starting at $n=N$, and sample its Fourier transform and first derivative in squared radius at $n$ starting at $n=M$. Allow either starting index to be zero. All three lists are rapidly decreasing.

* Put $I=N+2M-1-d/4$. There are exactly $\max(I,0)$ free parameters after the samples are given, assuming consistency. There are exactly $\max(-I,0)$ independent continuous linear conditions on the sequences for consistency.
* At $I=0$ every such sequence triple corresponds to exactly one function. The inverse series converges absolutely in every Schwartz seminorm. In dimension sixteen the three independent choices of $(N,M)$ are $(1,2),(3,1),(5,0)$.
* With $N,M\ge1$ and zero data in **every direction**, even Schwartz functions in dimensions divisible by four have a finite spherical harmonic expansion. At degree $h$ replace $d$ by $d+2h$ in the count, for each harmonic of that degree. The same holds for odd functions in dimensions congruent to two modulo four.

In dimension sixteen with $N=M=2$ only a single radial term survives. Normalizing at zero forces the [original modular function](../../../../../solo16/modular.pdf), including its positive lobes at squared distances in $(6,8),(10,12),\ldots$. This extends uniqueness from [radial functions](../README.md) to all even functions. The result requires zeros on spheres. It gives no such conclusion for zeros just on a lattice. General optimality is open.

## Where to check the proof

The argument for the index is included in full. Sections 3 and 4 prove continuation and polynomial growth for all weights, including negative powers of theta constants in small dimensions. Section 5 treats the sign and multiplicity of the additional elliptic pole and the horizontal segment at zero. Section 6 proves the exact image of the first sampling map. Section 7 trades a pair of reciprocal samples for two physical values using a positive moment matrix. Section 8 passes to arbitrary angular degrees by harmonic lifting. The proof needs independent review.

## Replay

Use Python with assertions enabled, and NumPy, SciPy and mpmath for the second check. Run from this directory with the two parent directories intact.

~~~sh
set -eo pipefail
python -ISB moments.py | diff -u moments.log -
python -B radial.py
~~~

* [Exact determinants](moments.py) · [Log](moments.log). Compare Taylor coefficients from the inverse hyperbolic tangent with the moment matrices evaluated by beta integrals for sizes 0 through 49.
* [Hankel inversion](radial.py) · [Log](radial.log). For every multiple of four from 4 to 32 take two Gaussian widths and test the physical formula at the origin and eight more shells. Compute the Fourier integral on the real axis after interpolating its principal part on a small circle. Invert directly by Bessel quadrature. The maximum absolute discrepancy divided by the scale in the script was below $3\cdot10^{-16}$ in the stored run. The acceptance tolerance is looser to accommodate numerical variation.

These calculations are checks on specific formulas. Neither is used as a proof.
