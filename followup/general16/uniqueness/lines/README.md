# What exact pair data force at the next two levels

**January 2 update.** A [shorter and stronger construction](../torus/README.md) now obstructs the Cohn–de Laat–Salmon bounds through six points. The stronger test using arbitrary squares of pair counts remains open in Euclidean space.

[Ten-page proof](lines.pdf) · [LaTeX](lines.tex) · [Plan](plan.md) · [Arithmetic](check.py)

In the units of this project the minimum distance is two. The objects in this paper are **moment data**. They have the permutation symmetries and separation of packing tuples, with positivity of linear counts at a marked site, then of linear counts at two marked sites. They need not arise from configurations. No bound on a determinant of an actual set of neighbors is assumed.

* **Three points.** If the squared distances up to 16 are even and the mean contact count is 4320, all squared distances are even. With frequency positivity this gives the sharp upper density. In particular **every** [pair obstruction](../README.md) agreeing with Barnes–Wall to radius four or more fails the triangle test. This conclusion does not need the fourth moment.
* **Four points.** There is no need to specify any local multiplicities. Write $n$ for the mean number of neighbors through squared distance 4.01. Let $A(r)$ be the sum per center of distances of squared lengths to the even integers, up to radius $r$. Then $A(r)$ is bounded by an absolute polynomial times $4320-n+K A(5)$. This also works for the number off the even shells. The contact deficit, a nonnegative spectral term and the excess in density can be charged to $A(R)$ at one absolute finite $R$. See (1.3). The constants are existential.
* At equality under this local support restriction, both real and frequency shells are spherical seven-designs and the radial pair data equal Barnes–Wall's at all distances.

The key operation is extending a marked edge by one step, keeping another point fixed. Use two consecutive marks and then a third to register the cost of a bend. Formula (6.4) uses the smaller of a geometric error and the actual test value, which is essential to preserving linear dependence. Comparing two suitable steps on the line returns any distant error to a smaller scale.

**Limits.** The [uniform obstruction to three-point bounds](../cyclic/README.md) has different short-distance data and stands. Theorems 2–3 leave open whether the unrestricted four-point method is sharp. They prove a conditional result for a larger class of objects than packings. A [shorter cutoff](../../cone/README.md) was already known for actual packings. There is no change to the unrestricted numerical upper bound.

## How to check

Start with Sections 2–4 for the three-point result. For the quantitative part, in Section 5 check the second use of the angular polynomial at a marked edge. The two-variable errors under the integral involve four sites. Reanchor at the error edge before bounding the two remaining counts. In Section 6 check that the products count each of the three possible coincidence terms once. Integration over thresholds uses Cauchy with two marks. These steps avoid assuming positivity at three marks. The only packing-specific Fourier input in Section 8 is the [contact kernel](../../defect/interpolate/full/even/quad/reverse/README.md), Theorem 2 there.

The proof is analytic. For ancillary rational calculations, use Python 3.10+ without optimization.

~~~sh
python3 -ISB check.py | diff -u check.log -
~~~

Run pdfLaTeX twice to rebuild the draft. The arithmetic checks do not verify the analysis. Independent review would be valuable.
