# Can the scalar counts and the signed wave method recover the current density bound?

[Proof](background.pdf) · [LaTeX](background.tex) · [Numerical discovery](search/README.md) · [Earlier wave inequality](../arc/README.md)

**No, for the comparisons in Theorem 3.** A positive radial pair of number density $0.094878$ has the required hard core, passes all the linear and cubic scalar tests considered here and has fewer than 6998 contacts in the pair measure. It even passes two proposed fourth powers.

| Excess width | 0.125 | 0.15 | 0.2 | 1.8 | 2 |
|---|---:|---:|---:|---:|---:|
| Linear, upper | 7038.91 | 7042.73 | 7052.68 | | |
| Cubic, upper | 7039.84 | 7044.76 | 7057.07 | | |
| Fourth power, upper | | | | 7099.26 | 7149.25 |

Here excess means squared distance minus four. The fourth powers have not been proved as packing constraints. The ball density represented by the pair is $0.02232769954\ldots$, above [the unrestricted bound](../../../tapered/README.md). Consequently this pair cannot arise from genuine packings.

For the site moments of frequency waves, the rank-one form in Theorem 2 passes every angular degree and every radial packing gauge on the band $0<|\xi|^2<3.67$. It passes the unit-ball and Blichfeldt gauges at all frequencies. Theorem 3 uses this form to rule out an entire family of comparisons using the two signed kernels from the previous work. One can vary the wave weights on the enlarged band arbitrarily, change profiles within stated limits, remove the costs of auxiliary clipping fields and allow arbitrary clipping levels. Even with this freedom there is a gap. The conclusion depends on the specified forms of the upper comparison and the allowed moment constraints.

At the next atom $3.67$, a specific quadratic estimate in this proof fails for a weight supported on just three spheres. That failure does not produce a better density bound. Another potential way forward is to exploit identities among the three choices of centre in triangle averages. First compare how the existing proof uses the physical three-point conditions missing from this example.

[A simple local separation](annulus/README.md) now answers this for the new pair using just a single degree-eight polynomial on contact stars. The comparison has also been reoptimized.

## Checking

Run `bash verify.sh` here. The exact checks need Python 3 and python-flint, tested with Python 3.12.3 and python-flint 0.9.0. The scripts use assertions, unset any Python optimization flags. The six programs check the source pair and counts, an independent calculation of exterior positivity, the gauge estimates, the linear terms, the squared angular integral and the sign change at the next atom. Using `--search` adds an independent numerical integration and the reconstruction from the saved seed. These optional steps also use SciPy and NumPy.
