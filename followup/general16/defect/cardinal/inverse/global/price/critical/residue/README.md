# Distant stationarity with every reference weight free

[13-page draft](residue.pdf) · [LaTeX](residue.tex) · [Plan](plan.md) · [Critical transition](../README.md) · [Extension to an infinite cone](cone/README.md)

At every positive Fourier cost $t$, if the positions of a state differ at only finitely many locations from a reference, and all sufficiently distant sites are stationary in mass and position, the whole weighted state must be the reference. **All masses may initially differ**, even infinitely far away. The exterior need only be stationary. No minimality is assumed in the interior.

For the least cost $t_*$, if positive, no fixed number of **new** locations on any reference can even approach it. One may change or delete any number of old masses. In fact one can optimize all of them at once by the clipped field in equation (6.3).

The earlier finite-change proof used the fields and gradients from a finite sum. Here the changes of masses can form infinite tails. After eliminating them, the gradient equation in Fourier series involves a product of two fields. Sampling the Laplace kernels in dimension sixteen gives a simple pole, and differentiating the quadratic phase gives a double pole. The first leading coefficient excludes every new residue except a possible odd-distance class. Intersections with a second family of poles eliminate this remaining class by finite Fourier inversion. No invertibility of a phase matrix on the occupied labels is needed.

These are analytical drafts. The results are conditional on positive Fourier cost, and the argument does not prove that the correct cost for ordinary packings is zero.

**Check.** The [numerical test](sample.py) compares a direct lattice sum of the Laplace integral at complex frequencies against the polar formula, including all sixteen components of the spatial gradient. It runs with NumPy and SciPy, using two quadrature orders. [Output](sample.log). This checks factors and signs in samples. No part of the proof uses floating-point output.
