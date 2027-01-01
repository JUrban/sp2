# A universal triangle law for the periodic even optima

[Seven-page draft](shear.pdf) · [Source](shear.tex) · [Question and proof path](plan.md) · [Arithmetic](check.py)

Normalize the minimum distance to two. Among periodic packings with **even squared distances** and volume sixteen per site, every center sees exactly the same number of triangles of each shape as a Barnes–Wall center. This holds to all distances. Even after fixing the first edge individually at squared length four or six, the counts of completions are forced. They can differ at eight. The results include the nonlattice optima.

A four-point count distinguishes the lattice property in this class. For each of the 4320 contacts out of a center, choose a second contact other than itself or its opposite. Count how often the parallelogram is completed. If the mean count reaches $4320\cdot4318$ the packing must be a lattice translate. An explicit nonlinear optimum misses some of these parallelograms even though every triangle count agrees.

## Proof and scope

* Lemma 3 is the main step. At the first differing shell of squared radius $2n$, the modular transformation in the second variable allows no difference below harmonic degree $4n$. There are at most $4n$ possible remaining inner products. Interchange the two variables to use this estimate.
* For actual sites use [the band kernel](../../../../solo16/modular.pdf), Theorem 3, to get visible squared frequencies in $0,2,3,\ldots$. No packing classification, search or numerical positivity certificate is required.
* For stationary formal data with a positive moment matrix on pairs, Theorem 5 proves the same triangle law in expectation under the even support and density hypotheses. The vital operation is a **partial Fourier transform**. A null linear count is orthogonal to every quadratic count. This transfers the shell support to the triangle measure and gives a shear identity.
* The [preceding paper](../README.md) uses positive linear counts at one and two marks. The unmarked moment matrix on pairs used here is an additional condition. Neither paper proves optimality for unrestricted packings.

For the rational arithmetic run `python3 -ISB check.py | diff -u check.log -`. These checks do not verify the analysis. Build with two runs of pdfLaTeX. The claims need independent review.
