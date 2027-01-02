# Infinite changes with summable mismatch

[Nine-page proof](tails.pdf) · [LaTeX](tails.tex) · [Plan](plan.md) · [Arithmetic checks](check.py) · [Log](check.log)

**Geometric estimate.** Compare a packing to the known periodic even optima at each site in a fixed large window. Allow an independent model and orientation at every site. As in the [original exterior theorem](../../../../../../localize/signed/relative/finite/README.md), assume covering radius at most six and summable mismatch, possibly modulo periods. If there are $d\ge2$ unbounded directions, the site positions agree with one reference up to errors
$$
     O(\exp(-cR^{\gamma_d})),\qquad
           \gamma_d=\frac{\log4}{\log((d+4)/(d+1))}.
$$
Here $R$ measures the distance in the unbounded directions from a fixed origin. This gives Gaussian decay at $d=2$ and exponent above 8.5 with no periods. It uses a sixth moment to select contact lines on which separation controls both longitudinal signs. The estimate does not prove that the exterior positions agree exactly.

**Application to the [weighted count](../README.md).** At any nonzero coefficient at which the periodic inequality holds, every such nonreference packing has strictly negative optimized gain. All weights may vary, as may infinitely many positions. Infinite tails of displacements are truncated at a smaller radius than the spacing between two copies. We keep the original weights far enough to avoid paying their squared errors again. Displacements are charged with a fractional power to absorb the gradient of the kernel at the scale of the exponentially small interaction. No sign has been determined at coefficient zero.

For a separate arithmetic check run the following command using Python and NumPy with assertions on.

~~~sh
python3 -B check.py | diff -u check.log -
~~~

The script verifies the two matrix identities used in the sixth-moment step on 4320 explicit roots under four orthogonal frames, for all 15 transverse choices of dimension. It checks the interaction algebra on a finite cyclic model at seven coefficients including an example with clipped weights. All of these are checks on the analytical argument, which needs independent review.
