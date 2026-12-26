# Stationary spectral packets

For a finite family in dimension $2m$ normalized by the joint real
Gaussian bound, the following estimates apply when $m\ge10^{24}$ and
the squared scaled separation is at least $.6366$. The parameter $D$
is $\Im z/\Re z$ in the first quadrant of the unit circle.

| Proof | Threshold for $D$ | Threshold with only classical spherical codes | Bound on $|z-i|^m \|A_z\|_{2\to2}$ |
|---|---:|---:|---:|
| [Laguerre](laguerre.md) | 2.1215 | 2.135 | $10M$ |
| [Quartic correction](quartic.md) | 2.09 | 2.11 | $100M$ |

The quartic proof builds on the Laguerre construction. It has a
separate [audit and refinement](../a51/README.md). The [spectral
obstruction](obstruction.md) rules out simultaneous subexponential
bounds on the continuous absolute-overlap integrals at $D\le2.02728$.
It includes arbitrary auxiliary spectral densities and coherent
mixtures of widths at least one. Its hypotheses matter for applying
the obstruction to any particular discrete estimate.

To replay the directed checks from the repository root, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for proof in check quartic green
do
    taskset -c 8 venv/bin/python -B sprint/a42/$proof.py
done
~~~

[greenfit.py](greenfit.py) generates the candidate slit coefficients
by numerical Chebyshev collocation. [optpoly.py](optpoly.py) is an
exploratory linear program for more general corrections with prescribed
complex root locations. For example its command arguments may be
`2.06 .8 -.05`, giving the target ratio and the radius and center
of the coefficient contour. Neither search script certifies a bound.
