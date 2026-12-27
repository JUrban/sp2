# Sharp local volume for perturbed contact configurations

[Ten-page research draft](strain.pdf) · [LaTeX](strain.tex) · [Plan](plan.md)

The centers of the unit balls form an arbitrary packing. At some of them suppose the neighborhood through radius seven is a sufficiently small perturbation of a member of the full class in the [contact star paper](../../solo16/stars/stars.pdf). This class includes both the Barnes–Wall lattice and non-lattice packings. Different sites may use different local references, with no global labeling hypothesis.

**Theorem 1** gives each passing site a disjoint region of volume at least 16 within distance $\sqrt3$. All the original unit balls are retained. The proof gives an additional volume
\[
  \frac{b_x}{135}-C b_x^2\ \ge\ \frac{b_x}{136},\qquad
  b_x=\sum_{y\in N_x} (|x-y|^2-4),
\]
where the $4320$ neighbors in $N_x$ correspond to the original contacts. The linear coefficient $1/135$ is optimal by uniform dilation. There is also a positive allowance on the boundary of the set of sites. The constants controlling the allowed perturbation, the quadratic term and the boundary are existential.

* Section 2 identifies overlapping reference configurations. Section 3 controls the motion of a contact star up to a rotation using infinitesimal rigidity.
* Sections 4 and 5 compare a local volume change to stretching along contacts. The contact segments carry a smoothed divergence-free stress. Its difference from the identity is a second derivative, and two integrations by parts leave a quadratic error in the interior.
* Section 6 shows why the assignment still fits inside radius $\sqrt3$ after the perturbation, including near the boundary. This part uses the polyhedral partition from the contact star paper.
* Section 7 gives a test in terms of near contacts and approximately integral inner products. It also combines the result with a uniform lower volume for all remaining sites. Section 8 gives a density inequality with a remainder and periodic equality in the restricted case.

The main theorem depends on the earlier [contact star results](../../solo16/stars/README.md), principally Theorems 1–3, 6, 8, 9 and the partition used to prove Theorem 8. The recognition test also uses Theorem 5. Only the numerical choice of a uniform allocation at remaining sites uses [the finite bound](../taper/README.md). Run `python -ISB check.py` here for the [supplementary checks](check.log) of constants, radii and tensor identities. This is a research proof awaiting independent review. It does not bound general density by the proposed optimum.
