# An upper bound for arbitrary packings in dimension sixteen

The [proof](criterion.md) and [certificate](weighted9/claim.json) give an upper bound of
**0.022455192541221** on the volume fraction of congruent balls in sixteen dimensions. The mathematical reduction uses the three-point bound of [Cohn, de Laat and Salmon](https://arxiv.org/abs/2206.15373), an extra projected spherical term at the center and a bound on the number of short paths around a long edge. It requires no periodicity, common underlying lattice, or additional distance hypothesis. The final refinement uses integrality of a neighbor count and eight spherical inequalities that depend on the individual radii. See [the weight calculation](weights.log). This is an upper bound. Optimality for general packings is open.

A [later fit and radial comparison](../../general16/share/README.md) with the same criterion give **0.022454232096732**. The second checker now also handles the smaller parameter $e$ and the high-degree table in that calculation.

## Check the bound

Use Python with NumPy and python-flint, C11 and C++20 with 128-bit integer support, and a little-endian platform with IEEE binary64, gradual underflow and correctly rounded basic arithmetic and square root. Development used Linux x86-64. In a repository clone first extract the pinned verifier with `unzip -nq deliverables/replay-inputs.zip` at the repository root. The standalone ZIP already has the source and license in the needed location. From `followup/solo16/universal` run

~~~sh
python -B weights.py
python -B verify.py --jobs 4
~~~

The [weight check](weights.py) proves the elementary polynomial bounds used with the individual radii at a long edge. The primary check accepts `--jobs 1` for serial replay. The recorded parallel run took about an hour, with most of that time in one of the four triangle partitions. Compare [the record](weighted9/verify.log). The check is independent of the searches. It uses exact rational and integer arithmetic for much of the proof and rigorous intervals for the remaining signs.

1. [ucore.py](ucore.py) tests the matrix minors and density quotient. The Fourier and tail tests use the substitutions $x\mapsto 1+2x$ and $x\mapsto 1/(1+2x)$ with positive denominators cleared, until all coefficients have the right sign. Finite intervals first map to a ray by an affine map and reciprocal. The short-edge test uses both partial sums of orders 181 and 182 of the exponential. Taylor's theorem bounds the true value between them, for either sign of the polynomial multiplier.
2. The projected kernel is a degree-21 spherical certificate from the earlier work included in [rerun2.json](../rerun2.json). It is embedded in the input, with each hexadecimal summand interpreted exactly. The pinned Calistra Labs C11 checker from [Alexey Kravatskiy's repository](https://github.com/alexlegeartis/SpherePackings) verifies definiteness and the cyclic three-variable inequality. The input translation and use of the C11 results follow [the earlier checker](../../../sprint/a19/bv3/certificate.py). Only the PSD tests and the three-variable sign are used. The auxiliary pair test makes no contribution.
3. [ubasis.py](ubasis.py) changes variables to $R=\sqrt r$, $S=\sqrt s$ and angle cosine $t$. For $d\ge T$ the bound $r+s-d\le\min(r,s)$ implies $-1\le t\le1/2$. Split each radius at the cap support boundary, enclose each segment outward and extend its polynomial to the resulting box. Use exact tensor Bernstein controls, rounded down for $-L$ and up for $\phi=R^2+S^2-2RSt-T$. For example, $x^j$ on the unit interval has controls $\binom ij/\binom nj$ in degree $n$.
4. [long.cc](long.cc) proves $-L\ge0$ or more generally $-L+\text{credit}\ge0$ on $\phi\ge0$. The credit is a lower bound for $-2BH$, computed on the whole box intersected with $d\ge T$. A test searches for $\lambda\ge0$ such that every lower control plus credit is at least $\lambda$ times the upper control of $\phi$. Independent constant scales can be absorbed in $\lambda$. De Casteljau half subdivision preserves enclosure by floors and ceilings. Every initial signed control has magnitude below $2^{60}$, credits are capped at $2^{59}$ and comparisons of fractions use 128-bit products.
5. [triangle.cc](triangle.cc) checks the sorted triangle sum on the cube. It uses direct evaluation, center value plus gradient bounds times radii, and restriction to faces certified by coordinatewise monotonicity. [uinterval.h](uinterval.h) rounds out one binary64 step after each basic operation. A shifted polynomial table uses the same polynomial at each origin, so the choice of origin affects only enclosure quality. The exponential in the long-edge check uses orders 14 and 15 at one 256th of the argument, followed by eight squarings. Build flags in [verify.py](verify.py) prevent contraction and unsafe arithmetic transformations. Exceptions, excessive depth or missing completion markers fail the check.

## A different arithmetic check

Run `python -B crosscheck.py` from the same directory. The [second record](weighted9/crosscheck.log) is for the same SHA-256 digest. Both implementations here are part of the same research project. They share the mathematical criterion.

[The second implementation](crosscheck.py) uses the explicit Laguerre coefficients, Schur complements and positive-ray substitution from the earlier work. The short-edge test multiplies by $e^{8r}$ and bounds it by a polynomial and an explicit tail. The spherical projection is reconstructed from the homogeneous Gegenbauer formula and checked via 128-bit Bernstein subdivision using [the second BV3 implementation](../../../sprint/a28/bv3/independent.py).

For the remaining signs, use variables $R=\sqrt{r}$, $S=\sqrt{s}$ and cosine $t$. Separately for the regions with and without the projected term, expand the **entire** kernel $L$ into powers of $32(R-1)-i$, $32(S-1)-j$ and $32t-k$. Choose integer origins so the variables are within $[-1,1]$ or refine the box. All Taylor coefficients are computed exactly, then stored by flooring after multiplication by $2^{48}$. In [integer.cc](integer.cc), all resulting polynomial tests use fixed-point intervals with integer endpoints at that scale. The square root routine checks the bounding integer squares. The choice of an initial guess does not affect the certificate. Horner evaluation also bounds the gradient. For discarded terms bound the absolute value by the coefficient magnitude and each partial by that magnitude times the respective exponent. A box meeting the end of the projection support uses both extensions. The value and first derivatives agree on the join.

For sorted triangles write the three radii as $\sqrt T-(\sqrt T-1)q$ with $q=u,uv,uvw$. Each taper becomes $q(\sqrt T+R)/(\sqrt T+1)$ for its own radius $R$. Cancel the common factor $u^2v/(\sqrt T+1)^2$. For the long-edge domain the two radii are affine in the first two variables and the third variable interpolates the cosine on its full interval. In the region needing a charge we use a polynomial upper estimate of $H$ on $|16d-j|\le1$ from [long_value](../partner_cross.py). It uses the order-184 series and geometric tail for $e^{j/2}$ at the center, then a Taylor polynomial for the displacement. The error bound includes the cost of truncating the coefficients. Take the smaller of this upper estimate and zero. The gradient test bounds this piecewise upper estimate on the box. We only restrict to monotone faces on the complete-triangle domain, since a different upper estimate may be selected in a smaller long-edge box.

## Numerical search

The certificate above uses nine radial coordinates, angular degrees through 16, Laguerre degree 77 and a cubic projection taper. The [saved fit](weighted9/fit.npz) can be [exported](search/export.py) from this directory. The [numerical log](weighted9/fit.log) records the cutting-plane iterations. To repeat rounding and compare bytes, use

~~~sh
python -B search/export.py weighted9/fit saved.json
cmp saved.json weighted9/claim.json
~~~

To solve once more on the saved grid, run the following in a fresh copy. The optional numerical search needs SciPy, CVXPY and CVXOPT. Changes of numerical libraries can change the output. Only the exact export above and the two sign checks are used to verify the result.

~~~sh
cd search
export PYTHONPATH="$(cd ../.. && pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared weight.cc -o weightscan.so
INIT=../weighted9/fit EPS=.008 EDGE=.02 DENSE=45 TE=2.8e-5 RE=1.6e-7 \
   SE=2.5e-6 REF=1 EIG=1.1e-8 IT=1 \
   python -B weightcap.py 1.61 77 9 8 1 6:3:4:1.684 fresh
python -B export.py fresh fresh.json
~~~

## Earlier certificates

Each subdirectory below contains a claim, both check records and a saved fit. To replay any one, pass its relative path ending in `/claim.json` to both scripts.

| Change | Strict density bound | Record |
|---|---:|---|
| Quadratic taper | 0.022472153949928 | [quadratic](quadratic/claim.json) |
| Cubic taper | 0.022471767523084 | [cubic](cubic/claim.json) |
| Integer count and midpoint | 0.022461698097630 | [integer](integer/claim.json) |
| Eight radial coordinates | 0.022458294666718 | [integer8](integer8/claim.json) |
| Weighted bounds, seven radial coordinates | 0.022458820819082 | [weighted7](weighted7/claim.json) |
| Weighted bounds, eight radial coordinates | 0.022456542605946 | [weighted](weighted/claim.json) |
| Weighted bounds, nine radial coordinates | **0.022455192541221** | [weighted9](weighted9/claim.json) |

For the earlier **0.022477587950648** use `python -B verify.py claim.json` and `python -B crosscheck.py claim.json`. Its [data](claim.json), [primary log](verify.log) and [second log](crosscheck.log) are preserved.

### Repeating the earlier numerical search

The [search](search/) uses SciPy, CVXPY and CVXOPT in addition to the proof dependencies. This optional step restarts from the last constraint grid and solves a floating-point SDP. It uses a different compiler mode from the proof checks. The last grid run reproduced both the saved solution and the certificate byte for byte on the development machine. Small differences between numerical libraries and machines are possible. The saved [solution](search/fit.npz) can be exported directly with `python -B export.py fit saved.json` from the search directory.

~~~sh
cd search
export PYTHONPATH="$(cd ../.. && pwd)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -ffast-math -fPIC -shared global.cc -o global.so
g++ -O3 -march=native -ffast-math -fPIC -shared price.cc -o pricescan.so
INIT=grid EPS=.009 EDGE=.035 DENSE=43 TE=5.e-5 RE=3.e-7 SE=5.e-6 IT=1 \
    python -B priced.py 1.61 69 6 8 1 6:3:3:1.70 regenerated
python -B export.py regenerated regenerated.json
cmp regenerated.json ../claim.json
~~~
