# Can small displacements persist far from a defect?

[Six-page estimate](entropy.pdf) · [TeX](entropy.tex) · [Plan](plan.md) · [Application to arbitrary stationary defects with a positive moment](section/section.pdf) · [Application source](section/section.tex)

There are two results, both research drafts. The first assumes site labels. The second removes the labels, uses the [box estimates](../box/README.md) to choose regions where they can be assigned, and constructs ordinary periodic packings.

## Every positive power of small displacements

Move the sites of a periodic even optimum in dimension sixteen, by a small amount and in any finite region. Fix an affine subspace of codimension at least two. Write $r$ for distance to it with a floor at one. Take $0<a<1$, $0<p\le1$. Then
$$
     \sum_y r(y)^{a-1}|u_y|^p
        \le C_{a,p}\sum_{\{y,z\}\in B}r(y)^a|u_z-u_y|^p,
$$
where $B$ consists only of those former contacts that now have length **below** two. The smallness threshold depends on the exponents and can be very small. No constants depend on the size of the disturbed region. Use the same estimate with $t^p$ replaced by $t(t+\varepsilon)^{p-1}$, uniformly in $\varepsilon>0$.

1. For a fixed site type two steps in any contact direction give a period. Convolve with a uniform segment in **every** such direction, plus a smooth kernel and two fundamental domains. The projected derivative is now an average of two actual contact increments, with nonnegative weights. This avoids applying a chain rule to a lattice difference.
2. On page four the potential is smoothed by adding the square of a small multiple of the local scale to the squared projection. The non-directional Hessian error costs the $p$th power of that multiple. The spatial weight grows nearly perpendicularly to the contact line, and an odd term gives the sign of the volume integral. Check that the several small constants can be chosen in the stated order. The auxiliary scalar has to be constant on rigid motions across the different site types.
3. On page five only the symmetric part of the smoothed gradient is needed. The derivative in the auxiliary scalar is handled separately. Use the full rigidity statement for arbitrary vector fields in Proposition 5 of the [reference paper](../../../../../../../solo16/modular.pdf). This is an important dependency. To absorb the actual nonlinear errors, combine inversion with monotonicity of the gradient of a radial power.

## Repeating defects of higher codimension

Use a law invariant under translations in a subspace $H$ of codimension at least two. Assume separation two, covering radius at most six and, per unit $H$-volume, finite expected sum of local mismatch times **any positive power** of transverse radius. Use arbitrary rotated local fits at every site. A negative relative volume implies that an ordinary periodic packing improves on Barnes–Wall. No sign has been proved. A zero charge with positive mismatch also precludes a uniform linear stability bonus.

1. [The flux theorem](../README.md) supplies a single placement with small total error on remote sections. A uniform gap at that precision could still cost too much. Pages 2–3 of the application use the two deterministic box estimates. In particular the discarded cubes are charged by boundary area even if an entire alternative phase occupies their interiors. The first threshold estimate is unconditional over the choice of threshold, with a bound on the cost for every parent which can survive.
2. Apply the first paper to the remaining sites. At an artificial far cut use the estimate **linear near zero**, send the cut to infinity and only then pass to fractional powers. The result controls every fixed inverse polynomial tolerance in a layer at some radius between $T$ and $2T$.
3. For the actual repetition, round orthogonal columns to periods of the random placement. Use much longer sides in the invariant directions. At transverse cuts remove the few failures, protect nearby layers and add small gaps in the directions of the face normals. Check the simultaneous joins at edges and corners before summing the calibrated local volume.

Neither proof uses numerical fitting. Each source builds with two passes of pdfLaTeX. These are geometric comparisons under structural hypotheses and await independent review. The case without a positive moment remains open for nonperiodic stationary laws in intermediate codimensions.
