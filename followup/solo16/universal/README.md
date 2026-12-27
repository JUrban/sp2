# An upper bound for arbitrary packings in dimension sixteen

The [proof](criterion.md) and [certificate](claim.json) give an upper bound of
**0.022477587950648** on the volume fraction of congruent balls in sixteen dimensions. The mathematical reduction uses the three-point bound of [Cohn, de Laat and Salmon](https://arxiv.org/abs/2206.15373), an extra projected spherical term at the center and a bound on the number of short paths around a long edge. It requires no periodicity, common underlying lattice, or additional distance hypothesis.

## Check the bound

Use Python with NumPy and python-flint, C11 and C++20 with 128-bit integer support, and a little-endian platform with IEEE binary64, gradual underflow and correctly rounded basic arithmetic and square root. Development used Linux x86-64. In a repository clone first extract the pinned verifier with `unzip -nq deliverables/replay-inputs.zip` at the repository root. The standalone ZIP already has the source and license in the needed location. From `followup/solo16/universal` run

~~~sh
python -B verify.py
~~~

Compare [the record](verify.log). The check is independent of the searches. It uses exact rational and integer arithmetic for much of the proof and rigorous intervals for the remaining signs.

1. [ucore.py](ucore.py) tests the matrix minors and density quotient. The Fourier and tail tests use the substitutions $x\mapsto 1+2x$ and $x\mapsto 1/(1+2x)$ with positive denominators cleared, until all coefficients have the right sign. Finite intervals first map to a ray by an affine map and reciprocal. The short-edge test uses both partial sums of orders 181 and 182 of the exponential. Taylor's theorem bounds the true value between them, for either sign of the polynomial multiplier.
2. The projected kernel is a degree-21 spherical certificate from the earlier work included in [rerun2.json](../rerun2.json). It is embedded in the input, with each hexadecimal summand interpreted exactly. The pinned Calistra Labs C11 checker from [Alexey Kravatskiy's repository](https://github.com/alexlegeartis/SpherePackings) verifies definiteness and the cyclic three-variable inequality. The input translation and use of the C11 results follow [the earlier checker](../../../sprint/a19/bv3/certificate.py). Only the PSD tests and the three-variable sign are used. The auxiliary pair test makes no contribution.
3. [ubasis.py](ubasis.py) changes variables to $R=\sqrt r$, $S=\sqrt s$ and angle cosine $t$. For $d\ge T$ the bound $r+s-d\le\min(r,s)$ implies $-1\le t\le1/2$. Split each radius at the cap support boundary, enclose each segment outward and extend its polynomial to the resulting box. Use exact tensor Bernstein controls, rounded down for $-L$ and up for $\phi=R^2+S^2-2RSt-T$. For example, $x^j$ on the unit interval has controls $\binom ij/\binom nj$ in degree $n$.
4. [long.cc](long.cc) proves $-L\ge0$ or more generally $-L+\text{credit}\ge0$ on $\phi\ge0$. The credit is a lower bound for $-2BH$, computed on the whole box intersected with $d\ge T$. A test searches for $\lambda\ge0$ such that every lower control plus credit is at least $\lambda$ times the upper control of $\phi$. Independent constant scales can be absorbed in $\lambda$. De Casteljau half subdivision preserves enclosure by floors and ceilings. Every initial signed control has magnitude below $2^{60}$, credits are capped at $2^{59}$ and comparisons of fractions use 128-bit products.
5. [triangle.cc](triangle.cc) checks the sorted triangle sum on the cube. It uses direct evaluation, center value plus gradient bounds times radii, and restriction to faces certified by coordinatewise monotonicity. [uinterval.h](uinterval.h) rounds out one binary64 step after each basic operation. A shifted polynomial table uses the same polynomial at each origin, so the choice of origin affects only enclosure quality. The exponential in the long-edge check uses orders 14 and 15 at one 256th of the argument, followed by eight squarings. Build flags in [verify.py](verify.py) prevent contraction and unsafe arithmetic transformations. Exceptions, excessive depth or missing completion markers fail the check.

## Numerical search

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
