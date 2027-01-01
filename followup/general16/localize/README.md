# Exact volume transport for the two sharp Fourier bounds

**[Ten-page proof](window.pdf)** · [Source](window.tex) · [Plan and dependencies](plan.md)

Theorem 1 addresses the finite-range question in the reader's January 1 memo. Normalize $E_8$ to minimum distance $\sqrt2$ and the Leech lattice to minimum distance two, both with covolume one.

* A continuous transport depending on a **fixed finite patch** makes every Voronoi volume at least one in every saturated packing in either dimension. A positive multiple of local mismatch can be added on the right. Only neighbors sharing a facet need exchange volume. The observation radius and constants are existential.
* In arbitrary periodic packings of center density $1-\epsilon$, the mean truncated mismatch on windows of radius $r$ around packing sites is at most $C(1+r)^d\epsilon/(1-\epsilon)$. Equation (1.1) compares the two distance functions in the whole window after a common orthogonal transformation. The exponent $d$ is necessary by periodic vacancies. Equation (8.1) covers arbitrary packings in finite windows.
* In every dimension the best lower volume certified using radius $R+3a$ is at least $(R/(R+a))^d$ times the true optimal volume per site, for separation $a$. The explicit transport in Proposition 12 uses the exact maximum count in a radius-$R$ ball. Computing this count still requires work.

## What to verify

1. **The signed square root** on pages 2–3. The inputs come from [Viazovska, Theorem 4 and (70)](https://arxiv.org/pdf/1603.04246#page=19) and [Cohn, Kumar, Miller, Radchenko and Viazovska, Section 4](https://arxiv.org/pdf/1603.06518#page=12). The sign changes across the double zeros of the Fourier transform. This makes the root Schwartz.
2. **Rigidity on a finite core** on pages 4–5. The minimal shell is a spherical 6-design in both cases. See [Nossek, Theorem 2.1](https://arxiv.org/pdf/1111.0772#page=2). Every infinitesimal flex on the entire lattice is rigid even without a growth hypothesis.
3. **Propagation** on pages 5–6. On an integral lattice the small alignment errors allow consistent lattice labels. Averaging the lifting error of a segment over a common intermediate point saves a factor of the observation radius.
4. **Calibration and absorption** on pages 7–8. The score from the truncated square is exactly zero on the reference. The possible loss elsewhere is proportional to the mismatch on that scale with a coefficient decreasing faster than any power of the radius. The inequality on the enlarged core controls the first-order error near the lattice. Compactness pays for the other patches.
5. For comparison see [Böröczky, Radchenko and Ramos](https://arxiv.org/abs/2303.07908), especially Theorems 1.5 and 1.6 on random spatial windows. Their constants are explicitly computable. The results here concern observations at sites and give no numerical patch size.

This is an analytic research draft requiring external review. There is no computer calculation to trust. Rebuild with two passes of `pdflatex window.tex`. The paper uses the known sharp Fourier results. In dimension sixteen we lack the needed nonnegative score and the simultaneous-zero argument. This does not change the unrestricted bound.
