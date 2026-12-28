# Intervals of visible frequencies

[Paper](visible.pdf) · [Source](visible.tex) · [Checks](check.py) · [Log](check.log)

A visible frequency of a periodic packing is one with nonzero Fourier coefficient of its center measure. This accounts for cancellation between translates, and it is independent of which lattice of periods is used to compute the sum. All distances in this guide are in the scale of unit balls.

* **Exact identity.** Sum a nonnegative function of actual pair distances. The result is a sum over all squared frequencies $s$, weighted by the squared magnitude of the Fourier coefficient and by $-\sin(\pi s)$ times a strictly positive function. At zero both sides have weight zero.
* **Sharp bound.** If the visible squared frequencies omit $(1,2),(3,4),\ldots$, all pair distances have even squared lengths, and all visible squared lengths are integral. The number of contacts at every point is $224+65536\rho$, with $\rho$ the number of centers per unit volume. A polynomial bound gives at most 4320, hence $\rho\le1/16$. Sections 1–4 do not depend on the other research drafts.
* **Periodicity.** If the Fourier transform of the center measure is a tempered complex measure supported on integral squared lengths, then the packing is periodic. The measure hypothesis matters. An autocorrelation gives averaged information and is a different object.
* **Truncation.** By applying Theorem 8 and (6.5) from [the earlier stability proof](../../solo16/modular.pdf), a sufficiently long finite initial list of intervals suffices for the bound and the classification at equality. The number of intervals is not explicit. Theorem 5 is a quantitative inequality for arbitrary packings. A denser packing must have excess weighted spectral mass in the specified intervals along any sequence witnessing the higher density.

Run `python -B check.py` in this directory with SymPy and mpmath. The contact coefficients are checked exactly. A second routine evaluates the arc, its Fourier image and the vertical formulas independently at several points. This floating-point test checks signs and normalization. The proof of the analytic identities uses no numerical tests.
