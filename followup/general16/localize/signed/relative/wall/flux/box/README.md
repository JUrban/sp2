# From local models to one placement on an entire cube

[Mean-square proof](box.pdf) · [TeX](box.tex) · [Development](plan.md) · [Endpoint estimate](sharp/strong.pdf) · [Endpoint source](sharp/strong.tex) · [Plan for the endpoint](sharp/plan.md)

These are deterministic geometric estimates, in particular in dimension sixteen. They apply to any fixed finite list of periodic separated sets up to Euclidean isometry. The positions in the packing can be arbitrary real points at separation two. Assume covering radius at most six.

At each site fit a fixed large ball to a model rooted at the site, in any frame. Call the local error $e_p$, with values from zero to one. In a cube of side $R$, fit the **whole cube** to a single rotated and translated model $Y$. Evaluate its error $u(x)$ in any fixed ball about each $x$ of the cube. Use the same capped local distance as in [Section 1](box.pdf). Write $E$ for the sum of the $e_p$ in the concentric double cube with fixed buffer, divided by $R^{d-1}$.

* [The first theorem](box.pdf) gives mean **squared** error at most $C E$. It removes the logarithmic loss of the [earlier deterministic result](../../README.md). The [related theorem on a stationary wall](../README.md) has a different proof via an averaged flux.
* [The endpoint theorem](sharp/strong.pdf) bounds the **mean absolute** error and the $L^{d/(d-1)}$ norm for normalized volume by $C E$. In dimension sixteen it gives
$$
     \int_0^1 \left(\frac{|\{x:u(x)>t\}|}{R^{16}}\right)^{15/16}\,dt
                  \le C E.
$$
This exponent is sharp. A smaller region cut out and filled with a different translate tests the scaling. The result also gives a global estimate for packings on all space with finite sum of errors.

No common chart, orientations, labeling or periods are initially given for the packing. The constants are existential. **The estimates alone do not turn high density into small local errors.** They also do not show that a large local error has a positive volume cost.

## Guide for proof review

1. **The chord operator.** Page two of the [first paper](box.pdf#page=2) gives the needed symmetric gradient estimate on the whole open cube. In the estimate on its adjoint, use one Fourier scale variable, splitting at $t=1/2$. This works for test functions up to the boundary by approximation.
2. **The fit on a good cube.** Pages 3–6. Dephase every reciprocal character by the orientation and translation fitted on this cube. The divergence estimate for a wave minus one has two small factors in the remaining error, the angle and the wave mismatch. Linearizing the multiplication of characters gives the symmetric gradient. Check absorption of the skew motion, and that freezing at the mean on the first bad child controls dyadic mean oscillation at every smaller scale.
3. **Compactness.** Pages 7–9. On an unbroken chain the frame differences sum as a geometric series. At any fixed depth the remaining bad descendants have a small **combined** volume. Thus on each surviving set the dephased characters have strong limits. If two frames drift by more than order one over the cube, a weak limit has modulus zero on one set and one on the other. Invariance on lines and density of lattice directions forbid this. The exact character equation identifies the common placement.
4. **From the square to the endpoint.** Pages 1–3 of the [second paper](sharp/strong.pdf). First remove enlarged bad boxes using disjoint energy supports. Their total boundary area matters. Sum squared rotations from the large scales down, using physical length in the denominator. The geometric series now runs in the other direction. Project each dephased character onto its own direction to gain a square of the angle.
5. **Thresholds.** Pages 3–7. The projections control enough directions to give compactness modulo one rigid motion, even on a cube with boundary. Keep the old derivative direction after absorbing the skew motion. Choose the independent directions seeing any given phase error from a fixed finite list. On their lines use the variation and the mean, then apply Loomis–Whitney separately at each threshold.

No enumeration or numerical fitting enters. Rebuild the two papers with two passes of pdfLaTeX in their respective directories. These are research drafts awaiting independent review.
