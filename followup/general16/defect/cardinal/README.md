# A signed partition of unity and local oscillations

[Six-page proof](cardinal.pdf) · [TeX](cardinal.tex) · [matching plan](plan.md)

For a packing $P$ of minimum distance two write $V_P(x)=\sum_{p\in P} C(x-p)$ with the real radial Schwartz function of Proposition 3. Its mass is 16. It is positive before distance two, is nonpositive thereafter, and has Fourier transform vanishing at squared frequencies $2,3,\ldots$ with simple zeros. The transform changes sign.

* **Exact recognition.** For nonempty $P$, constancy of $V_P$, the inequality $V_P\ge1$ throughout space, and membership in the [known periodic even equality families](../../../solo16/modular.pdf) are equivalent. At every center the field is at most one. For each of these equality cases it equals one everywhere.
* **Sharp bound with an error term.** There are fixed $A,\epsilon>0$ and $0<\lambda<1$. In every ball of radius $R\ge1$, sixteen times the center count is at most the volume plus $\lambda$ times the integral of $(V_P-1-\epsilon)_+$ on points where $V_P$ also falls below $1-\epsilon$ within distance $A$, up to $O(R^{15})$. This even pays for an integrated local fitting error. There is no boundary cost on a period torus.
* **Consequences.** Either one-sided bound on the field with that tolerance implies sharpness. One can truncate the diagnostic at a fixed radius after halving the tolerance. A positive fractional density excess requires nearby peaks and dips on a positive fraction of space. The tolerances are existential. We have no general bound controlling the peaks.

The estimates use the local volume identity and low-frequency estimates of [the modular paper, Section 6](../../../solo16/modular.pdf). Their hypotheses at the stage used here require only two-separation. The signs in Proposition 3 use the analytic pairs from [the two-color argument](../color/color.pdf) and [the visible spectrum argument](../../visible/visible.pdf). The independent issue for Hall's condition is the negative part of the signed matrix on two references.

## Reproduce the normalization check

Run `python card.py` here with the numerical environment of [theta_check.py](../../../solo16/theta_check.py). [Sample output](card.log) checks both directions of the radial Fourier transform with the rescaling $D(x)=\widehat C(x/\sqrt2)/16$. The differences were below $10^{-15}$. The proof uses no numerical tests.
## Further results

* [Interpolation of values and first derivatives](jet/README.md) characterizes exactly the rapidly decreasing data on any reference obtained from functions with zero sums on all references through spherical Fourier zeros. This solves the first-order conditions for a proposed matching inequality.
* [Local contraction](bend/README.md) proves the second variation bound for a different sufficient condition. It gives the sign on small translations and more generally for arbitrary tests whose supports undergo small movements. Neither result proves the sign for all relative positions.
* [Independent movements with arbitrary weights](phase/README.md) proves the signed energy inequality for finite packings sufficiently close to one of the 256 translates in the reciprocal lattice. A separate pair of necessary tests applies to any real translate, with strict versions giving sufficiency.
* [Changing the orientation](common/README.md) allows input labels in all fifteen other cosets of Barnes–Wall in either common even unimodular lattice. Arbitrary real weights and small independent movements are allowed. The [moving shared sites](common/adjoint/README.md) and [product-grid](common/adjoint/product/README.md) papers extend this to all sixteen cosets in both grids.
* [The modular pair sum and the signed field](prob/README.md) bounds variation through order 32 in terms of density and the signed modular pair sum, for arbitrary packings. A separate estimate permits vector marks. The spectral bounds match both endpoint regimes.
* [Positive smoothing](mean/README.md) makes the partition strictly positive up to a parameter determined by a single imaginary Fourier zero. The related test at one center on the unsmoothed field fails on saturated periodic packings even for mixtures of arbitrary quadratic tests in finitely many derivatives.
* [An inverse on arbitrary packings](inverse/README.md) bounds the row sum of the absolute interactions below 0.482 and gives positive weights making the signed field exactly one at every site. A bound on its spatial mean is open.
