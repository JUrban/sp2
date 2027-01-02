# Exterior determination across an infinite cone

[12-page proof](cone.pdf) · [LaTeX](cone.tex) · [Plan](plan.md) · [Finite case and transform formulas](../README.md)

For the signed interaction $K=C+tM$ at **any positive cost** $t$, suppose the positions of a weighted state agree with a reference outside a cone strictly narrower than a half-space. Inside the cone there may be arbitrary changes of positions, and **every weight can vary anywhere**. Assume the masses in unit balls are uniformly bounded. Impose only the two equilibrium equations outside the cone, one from changing the mass, one from changing the position. Then the state is exactly the reference. No minimality or stationarity in the interior is needed.

[Theorem 3, pages 10–12](cone.pdf#page=10) even allows nonzero exterior errors in position decreasing sufficiently rapidly. For example $o((1+r)^{-15/2}e^{-\pi r})$ suffices. The exact hypothesis is a directional limit. There is no prescribed convergence rate on the weights.

## Review

1. **Pages 2–5.** The new positions can give a dense set of candidate poles. Group them by exact centers, approach each first-layer pole radially and first multiply by the squared distance parameter. For the second limit, the tangential derivative of each leading numerator vanishes. This restores domination when multiplying by only one power. The argument does not assume the combined sum extends meromorphically past these dense poles.
2. **Pages 6–8.** Continue the resulting identity for one center. Intersect with unshifted quadrics arbitrarily far away, keeping the imaginary direction inside the open cone of convergence. One exposed source dominates. Varying the center realizes every character of the label group.
3. **Pages 9–10.** Only finitely many residues remain. The full continuation is now justified in the tube. Infinitely many successive force poles rule out every remaining change.
4. **Pages 11–12.** At a shifted center, pair each small displacement with its original label before Fourier transformation. After taking out the translation factor the difference has a uniform position derivative estimate.

This draft needs independent review. There is no deduction that every nonreference ground state would have such an exterior. In particular uniform upper density zero of defects does not imply the conical hypothesis. General packing optimality remains open.
