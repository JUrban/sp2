# Vertical saddle estimates

* [Descent](descent.md) derives explicit bounds for general analytic perturbations. It covers the original small parameter, the rational tilt through $\epsilon=10^{-25}$ for the saddle step, and the Poisson tilt.
* [Endpoint](poisson.md) extends the Poisson estimate to $s=1$, controls the high-energy integral, and sharpens the conversion of the arc estimate to a packing exponent. The example uses the packet and arc inputs in [Astra 14](../a14/packing.md).
* [Midline cut](slit.md) treats the stronger slit input of [Astra 14](../a14/slit.md), including the turning point and both banks. With the cited packet estimate at $D=3.96$, its example gives an asymptotic gain above $1.5239\cdot10^{-11}$ bits per dimension.

From the repository root, replay the scalar inequalities using the command

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 8 venv/bin/python sprint/a12/check.py

The checker uses exact rational arithmetic. The analytic proofs and external inputs require separate review. No effective threshold dimension is claimed.
