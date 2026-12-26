# Finite matrix graphs, entropy and angular multipliers

All logs are natural. Write $\Delta_n$ for the unrestricted packing
density, $\Lambda=\tfrac12\log(2\pi/e)$ and
$\alpha=2.3381\ldots$ for the lowest Dirichlet energy of
$-d^2/dt^2+t$ on the half-line.

The strongest graph construction here gives
$$
 \log\Delta_n\le -n\Lambda+\alpha(\pi^2 n/6)^{1/3}
                                       +O((\log n)^2).
$$
A second proof obtains $\limsup\Delta_n^{2/n}\le e/(2\pi)$ from
one-dimensional matrix functions, Gaussian integrals and finite
permutation groups. This second route avoids spherical representation
theory. Both concern the benchmark exponent. Stronger asymptotic
packing bounds using other methods are available elsewhere in
this project.

A limitation of the graph method also follows. Even arbitrary numbers
of rows, labels, stabilizer types and multiplicities cannot give a
strict exponential improvement in the ordinary projected graph
quotient. The argument applies to general positive semidefinite block
kernels. For polylogarithmically many rows the Airy correction is
forced as well. These are lower bounds on the **values of particular
upper-bound formulas**. No density lower bound or obstruction to
general linear programming is asserted.

## Which files prove what

| Result | Route |
|---|---|
| Ground-up heat graph packing proof | [Finite Fourier simplex argument](heat.md), [tensor truncations](entropy.md), [Gaussian curves](gaussian.md) |
| Sharp matrix entropy inequality and a matrix Nash inequality | [Heat evolution and an integrated pair weight](sharp.md) |
| All-row obstruction to annular projection, at least $\frac1{10}\sqrt n\,e^{-n\Lambda}$ | [Modulation and annulus sampling](universal.md), using [the matrix Nash bound](sharp.md) |
| Single-type packing upper bound through $O(\log^3 n)$ | [Explicit interlacing grid](grid.md), [finite unit-cell trial](upper.md) |
| Mixed packing upper bound through $O(\log^2 n)$ | [Operator estimates and selection of stabilizers](mixture.md), using [the mixed graph inequality](../../a57/matrix.md) |
| Matching lower estimate through $O(\log^3 n)$ when $p=O(\log^2 n)$ | [Ground-state inequality](barrier.md), [exact moments](moments.md), [Airy test](lower.md), [positive matrix coefficients](matrix.md), [latitude restriction](latitude.md) |
| Finite spherical multipliers with varying matrix weights and stabilizer overlap | [Full graph, signed paths and the mixed inequality](multiplier.md) |
| Heat mixtures and positive power series, [all finite dimensions](universal.md) | [Divided differences and tilts](spectral.md) |
| Single spherical frequency step in Euclidean space, all radii | [Laplace transforms and the Bessel equation](bessel.md) |
| Single spherical harmonic multiplier, all degrees | [Scalar tangent lemma](tangent.md), [exact antipodal tilt](antipodal.md), [angular moments](harmonic.md), [uniform estimate and Airy transfer](uniform.md) |

The spherical calculations use the finite formulas of
[the earlier construction](../longer.md) and the representation
inputs in [the Casimir calculation](../../a34/casimir.md).
The [finite data table](../README.md) is separate. The arguments
here are asymptotic and do not supply dimension cutoffs for the
implicit constants.

## Two useful intermediate conclusions

For every finite Hermitian positive semidefinite matrix field
$A$ on $\mathbb R^n$ that is bounded, compactly supported and in
$H^1$, with $\int\operatorname{tr}A^2=1$, put
$$
 E=\int\|\nabla A\|_{\rm HS}^2,\quad \rho=\int A^2,\quad
 D=\int\operatorname{tr}(A^2\log A^2)-\operatorname{tr}(\rho\log\rho).
$$
The [entropy inequality](sharp.md) gives
$$
 E e^{-2D/n}\ge4n,\qquad
 E\left\|\int A\right\|_{\rm HS}^{4/n}\ge4n.
$$
The first constant is sharp over all finite matrix sizes.
The [Gaussian construction](gaussian.md) approaches it already in
one dimension. The second inequality drives the [universal
obstruction](universal.md).

For $p$ ambient rows, $n\ge2p+5$, any positive matrix coefficient
system as in [the matrix proof](matrix.md), and any allowed
threshold, the ordinary annular number $\mathcal B$ satisfies
$$
 \log\mathcal B\ge -n\Lambda+\alpha(\pi^2 n/6)^{1/3}
                 -O(p\log(en/p)+(\log n)^2).
$$
There is no gap or label-size condition. The same row-dependent
estimate applies to the single harmonic multiplier and the positive
power series described above. For these multipliers the general
obstruction remains at least $c\sqrt n\,e^{-n\Lambda}$.
For [harmonic mixtures](antipodal.md) and [Euclidean spherical
steps](bessel.md) supported up to the first turning point or
slightly beyond, the actual threshold is sufficient. The more
general mixture extensions require a lower estimate on the aggregate
threshold. They do not address arbitrary cancellations between
oscillatory multipliers.

## Checks

The proofs are analytic. [audit.py](audit.py) provides small
independent rational checks of Weyl products, Vandermonde tiling,
the rational cut transform, full-graph harmonic multiplication and
the constants in the tangent lemma.
It also runs floating-point cross-checks of the logarithmic moments
and the Gaussian limit. These numerical checks have no role in the
proofs. From the project root run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 8 \
    venv/bin/python sprint/a35/beyond/audit.py
~~~

See [the recorded output](audit.log).
