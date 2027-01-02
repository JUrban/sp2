# Absolute error and a local inequality

[The seven-page proof](descend.pdf) · [TeX](descend.tex) · [Plan](plan.md) · [Fourth-order inputs](../README.md)

A stationary packing at or above the target has a fixed positive fraction of its absolute distance-rounding error in some fixed ball at **definite deviations**, where the squared distance misses the even integers by at least a certain positive constant. The absolute errors at any other radius and density excess are controlled by the frequency of these deviations. This addresses cancellation of the two signs. The constants are existential. There is no lower bound on the frequency itself.

The argument applies also to formal fourth-order packing data with one more inequality. The extra test uses only first and second moments of the neighbors at squared radii below thirteen from a root. Its proof uses a whole integral contact star and the [infinitesimal jamming theorem](../../../../../../../../solo16/stars/README.md). Equivalently for the argument one may assume the contact-star data through order two can be realized separately at every pair of marks of squared separation in $[5,13)$.

* On the four bands centered at 6, 8, 10 and 12, resolve a marked site onto shorter edges using the polynomial $t(t^2-1)(t^2-4)$ on its products with the rounded star. This is the only use of the additional inequality.
* Control the linear bending cost of each nearly opposite pair of contacts by projecting onto a third contact. For the two repeated choices use the one-sided contact stretch.
* Starting at squared length fourteen the degree-seven projection test forces a useful direction even in mean. Two steps of a contact line move to shorter edges. This induction uses no realizability beyond the usual moment assumptions.
* Apply the [finite quadratic comparison](../finite.pdf) to absorb the small deviations. For actual packings shorter sufficient cutoffs for the sharp density conclusion alone were already known.

All proofs here are mathematical drafts needing independent review. This argument leaves open what fourth-order moment positivity on its own forces, and how to pay for substantial off-shell deviations.

See [the conditioning theorem](lift/README.md) for a way to remove the extra assumption using local moment extensions involving at most 128 sites.
