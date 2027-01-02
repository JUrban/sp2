# What must a law with negative charge look like?

[Ten-page theorem](ground.pdf) · [TeX](ground.tex) · [Research plan](plan.md) · [Small arithmetic checks](check.py) · [The relative sign question](../README.md)

A counterexample to general optimality would produce a balanced law on packings with **every finite change** controlled by the same interaction. Centers carry one real amplitude between zero and two. The law can have infinite total mass, but it has finite integrated mismatch with the known optima. These claims are necessary conditions. They do not give a new general upper bound.

For an ordinary cube use volume divided by sixteen minus population. To this add the sum of squared deviations of the amplitudes from one, and a positive multiple of a field error. Each site emits an amplitude times the function in (1.1). Charge the square of the difference from a constant field, dividing locally by one plus a bump centered at each site.

There is a finite critical coefficient if any law has strictly negative relative volume. All periodic packings have nonnegative total cost there. Selected samples minimize that cost under finite rearrangements even when they change the count.

* A zero-amplitude insertion costs exactly zero in the first two terms. But it gives a discount on the field error. Even one feasible insertion would force zero error on an open set, hence on the entire space. The only such configurations are the reference packings with unit amplitudes, and those admit no insertion.
* The amplitudes, a force balance on every finite contact network with boundary, and a weighted replacement test all follow from a single scalar field. Equation (4.2) gives the exact nonlinear remainder.
* On every cube, up to an error of surface order, the excess count agrees with the total of the two nonnegative costs. It is also comparable to local mismatch. In particular every cube in which the integrated mismatch exceeds a large enough constant times boundary area gives a periodic improvement.
* The unresolved case where a negative charge could exist without an ordinary improvement now has a uniform surface bound in every cube of the selected samples. This concerns the difference between the two conjectures. It leaves the positive density problem open as well.

## Points for review

1. Ground state selection allows signed changes of amplitude but demands nonnegative amplitudes throughout. This matters for the visible-kernel step of Lemma 2. It also uses the covering radius of **all** the periodic even optima.
2. In Proposition 3 normalize by local mismatch. Although mass can disappear towards the references, the negative part of the unmarked integrand has compact support away from them. The real issue is to avoid losing the entire law.
3. Proposition 4 works on the limiting law. A strict improvement may require exact touching and need not be feasible in nearby samples. Inspect the selection argument and the absolute integrability of the changes of volume and of the interaction, separately.
4. Use standard Python with assertions enabled to run `python3 -ISB check.py`. It checks the scalar inequalities and the identity on a finite sample with rational entries. These are checks on the algebra only. The analytic proof needs independent review. The references to earlier internal results are listed on page ten.
