# Joint harmonic fits for unrestricted packing bounds

[All 39 strict upper bounds](results.csv) · [Combined replay](replay.log) · [Witnesses](certificates)

Every dimension from 9 through 48 except 24 improves. The median relative decrease is 806.9184 parts per million. Fourteen decreases exceed 0.1%. The five largest are shown here.

| Dimension | Strict upper bound | Earlier upper bound | Decrease in ppm |
|---:|---:|---:|---:|
| 39 | 0.000010028890589372 | 0.000010050103246231 | 2110.6904 |
| 48 | 4.0081423329643E-7 | 4.0164990981028E-7 | 2080.6092 |
| 42 | 0.0000035635991990641 | 0.0000035702490864157 | 1862.5836 |
| 30 | 0.00023357866227753 | 0.00023400459406438 | 1820.1856 |
| 40 | 0.0000071856992493179 | 0.0000071986580326358 | 1800.1665 |

The comparison is against [the earlier workspace table](../../bounds/results.csv). Density means occupied volume fraction. All bounds are strict and apply to arbitrary congruent ball packings. They leave the exact densities open. No priority claim is intended.

The method uses the [cyclic bound and amplitude argument](../../bounds/README.md), including the spherical code estimates used there. The change is to **fit the short, mixed and long harmonic coefficients together**, with the triangle constraints for the short block restricted to the interval where three short displacements can occur. The angular polynomial on the short shell can have a slightly larger value at one in exchange for an improved allowance near the outer edge of the long shell.

## Verification

Run this from the repository root with the pinned SpherePackings checkout, python-flint and a C11 compiler.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 5 venv/bin/python sprint/a09/replay.py --table
~~~

Positional dimension arguments without `--table` check a subset. The two parts can also run separately. In that case compare the SHA-256 digests of the ordered lists of squared cutoffs and count bounds printed by the two scripts.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 5 venv/bin/python sprint/a09/counts.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 5 venv/bin/python sprint/a09/replay.py --separate-counts --table
~~~

The spherical inputs come from the pinned release and from [bounds/caps](../../bounds/caps). The checker compiles the original C11 verifier from Kremer and Calistra Labs without fast math or contraction. In dimension 9 the proof uses the published bound of 373 on the **average** number of neighbors at distances below 1.003012 times the minimum distance, from [de Laat, de Oliveira Filho and Vallentin, Theorem 1.4 and Table 2](https://arxiv.org/abs/1206.2608). That calculation is an external input. Dimensions 10 and 11 require no such count bounds.

## Proof

Use the notation of [the workspace proof](../../bounds/README.md). Write \(x=v-1\) for the normalized squared radius minus one, \(g(v)=a\exp(-\phi(x))\) on \(0\le x\le R<1\) and zero outside. The verifier checks the increasing convex polygonal function \(\phi\) on the full support. The short interval ends at \(x=b\), a knot of this function. At that endpoint take the short shell. The radial inequalities are checked with both choices.

Let \(G_j\) be the dimension-specific Gegenbauer polynomials normalized at one. Use the three polynomials
\[
 A(t)=\sum_j c_j G_j(t),\qquad
 L(t)=\sum_j l_j G_j(t),\qquad
 D(t)=\sum_j d_j G_j(t).
\]
They govern short-short, short-long and long-long pairs of displacements, respectively. All coefficients are rational. The checker verifies
\[
 c_0=1,\qquad c_j,d_j\ge0,\qquad l_j^2\le c_jd_j.
\]
Write \(B=A(1)\). For nonzero displacements the kernel is the applicable polynomial at their angle cosine multiplied by \(Cg(v)g(v')/B^2\). The origin entry is \(C\). Origin-to-neighbor entries are \(-Cg(v)/B\) on the short interval and \(-Cl_0 g(v)/B\) on the long interval. This is a Gram kernel by the Gegenbauer addition theorem, using the short Gram vector of degree zero at the origin.

For the distinct-center cyclic sum, order the squared sides as \(T,TU,TW\), with \(1\le U\le W\) and \(T\ge1\). If the largest exceeds \(1+R\), the only possible surviving term has cosine at most \(1/2\). Exact root isolation proves \(A,L<0\) on \([-1,1/2]\), and
\[
 D<0\qquad\text{on}\quad [-1,1-(1+b)/(2(1+R))].
\]
The latter inequality also handles all-long triangles. Indeed every opposite squared side is then at least \(1+b\), and the angle cosine is increasing in each adjacent squared length in this range.

With all three sides in support, the three multipliers after removing common positive factors are
\[
 1,\qquad g(TW)/g(TU),\qquad g(TW)/g(T).
\]
For three short sides the argument in [bounds](../../bounds/README.md) applies on \([0,b]\). Convexity makes each ratio and the last-to-middle ratio nonincreasing with \(T\). The first term is negative. The polynomial \(A\) is increasing above \(1/2\), as certified by its derivative expansion there. If only the last term is positive, factor out the middle multiplier and use monotonicity of the last-to-middle ratio while the bracket is positive. Thus the unit-scale triangle test suffices. The two mixed cases use the pinned two-shell interval verifier. It bounds the second term together with the positive part of the last term at the smallest possible scale in each box. The first term uses either \(A\) or \(L\) at a cosine at most \(1/2\). These tests cover every shape and scale. The full profile remains in use for mixed triangles.

The pair allowances per unit origin cost are
\[
 \frac{g(v)}B(2-g(v)),\qquad
 \frac{g(v)}B\left(2l_0-\frac{D(1)}B g(v)\right).
\]
The [radial checker](../../bounds/verify.py) certifies the two unbounded rays by exact polynomial construction and root isolation. It proves all finite interval inequalities by Arb enclosures, adding the same count allowances as the comparison bounds. The periodic summation argument and the limit over repeated large windows in [the workspace proof](../../bounds/README.md) therefore apply verbatim.

## Numerical discovery

The LP in [joint.py](joint.py) uses scaled columns and adds separating planes for the two-by-two positive semidefinite constraints and angular sign inequalities. The objective penalizes \(A(1)\) and the long diagonal \(D(1)\) while rewarding \(l_0\). The simpler search in [angular.py](angular.py) holds \(A\) fixed. The numerical driver [refit.py](refit.py) calls [radial.py](radial.py) for a fresh radial fit and saves improvements passing the continuous sign checks. Replay imports none of those optimizers. The sampled LP by itself gives no proof.

[Radius search](dilate.py) varies the knot radii and ordinates. Multiplying both by the same positive factor preserves the slopes and shifts the outer edge. [Mixture search](mixture.py) fits several candidate angular blocks to a common profile and split using different relative costs for the long coefficients. The amplitude of each candidate is set to \(a_i=\eta B_i\) for a common \(\eta>0\). Per unit origin cost its short and long pair allowances are then
\[
  2\eta h-\eta^2 h^2 B_i,\qquad
  2\eta h l_{i,0}-\eta^2 h^2 D_i(1),\qquad h=\exp(-\phi(v-1)).
\]
These are linear in the blocks with \(c_{i,0}=1\). A radial LP can allocate nonnegative costs \(C_i\) to the candidates. Dividing by the sum of those costs gives convex weights. Taking the weighted mean of each block, summing the origin costs, and using amplitude \(\eta B\) for the combined block gives a single kernel of the original form. The actual rounded coefficients are checked from scratch, so no numerical assertion about exact convexity or the optimal LP objective enters the proof.

The search needs NumPy, SciPy and HiGHS in addition to the proof dependencies. To try the joint fit and a radial mixture in dimension 30, run the commands below. The search scripts save a candidate only if it tightens the existing endpoint and passes their angular and radial checks. Replay the combined proof after changing certificates.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 5 venv/bin/python sprint/a09/refit.py 30 -j 29 --benefit 0.001
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 5 venv/bin/python sprint/a09/mixture.py 30 -j 28
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 5 venv/bin/python sprint/a09/dilate.py 30 -j 29 -m 0.016 --benefit 0.0017 --radius 1.012 --steep 1.012
~~~

The 39D search that adjusts both the amplitude and support can be run with

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 5 venv/bin/python sprint/a09/mixture.py 39 -j 28 -m .012 --radius 1.008 --steep 1.008 --sweep .001 .08 --sweep .0016 .07 --sweep .0024 .12
~~~

For fixed angular blocks and profile, [amplitude.py](amplitude.py) explores a finite grid of amplitudes by adding columns to the radial LP. On either shell the pair allowance is concave in the amplitude, so using the cost-weighted mean amplitude preserves feasibility in exact arithmetic. Final verification uses the exported rational parameters. As in the original search, only the proof witnesses and their inputs are needed to verify the result.

## Provenance

The short profile seeds, previous kernel data, Laguerre evaluation, HiGHS wrapper, and several continuous sign routines come from Alexey Kravatskiy's [pinned SpherePackings research tree](https://github.com/alexlegeartis/SpherePackings/tree/2c4de7105a1fe291f46628212d1147f56e9aba82/research). The sampled mixed angular constraints extend the [contact layer search](https://github.com/alexlegeartis/SpherePackings/blob/2c4de7105a1fe291f46628212d1147f56e9aba82/research/contact_layers_20261225/search.py). The multi-column exchange in `mixture.py` adapts its [nested radial search](https://github.com/alexlegeartis/SpherePackings/blob/2c4de7105a1fe291f46628212d1147f56e9aba82/research/nested_counts_37_20261225/search.py). The spherical verifier and its inputs are described in [bounds](../../bounds/README.md).
