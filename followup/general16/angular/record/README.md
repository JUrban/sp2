# An upper bound of 6999 for the 16-dimensional kissing number

**Claim for review, December 29, 2026.** There do not exist $7000$ points on the unit sphere in $\mathbb R^{16}$ with inner products at most $1/2$ between distinct points. This includes arbitrary kissing configurations. A larger code would contain such a subset.

[Eight-page draft](kiss.pdf) · [Certificate](6999/neighbors_16.json.xz) · [Replay](check.py) · [First log](6999/full.log) · [Second log](6999/cover.log) · [Attribution](kr/README.md)

Run either check from this directory. Both use Python 3.10+ and a C++20 compiler with OpenMP and signed 128-bit integers.

~~~sh
bash cover.sh 6999 8
KISSING_FULL_DEGREE=1 python3 -SB check.py --bound 6999 --jobs 8 --combine
~~~

The main result is the certificate. No numerical optimization, external download or third-party Python package is needed to verify it. The SHA-256 digest of the decompressed bytes is `ec962c2dc1f3e00bd9238e83a94704e920edeedef247ee4916c1dd530c3701a2`. The verifier checks 37 positive definite matrices, 72 nonnegative pair coefficients, 436 nonnegative base prices, 195 additional positive prices and the sign over the continuum of triples. The [numerical search](../search/README.md) is optional. The [standalone subdivision](verification.md) passed on 18,471,547 boxes, including a [replay with undefined behavior checks](6999/cover.log). The [upstream subdivision](kr/upper_bounds/triple.cpp) with a [new allowance](rank.md) and a [new option for slope changes](combine.py) passed on 5,934,999 boxes using full degree throughout.

Compare the [prior benchmark of 7117](../plan.md). The argument here builds on Alexey Kravatskiy's [coupled test](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/COUPLED.md), [bisector inequalities](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/BISECTORS.md) and [adaptive charges](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/ADAPTIVE.md). His source files are included unchanged under the MIT license. The driver raises the visit limit and replaces the two positive-sum allowances by the exact maximum $\min(1+t,-15t)$ in a temporary copy. It adds the new directions from `tilt` in mode 2. With `--combine` it also tests a common convex combination of two upper bounds on a box. The improved numerical witness uses his published witness for 7117 as a starting point. I make no claim of priority over any results I have not seen.

## What the proof checks

For a putative code of $N=7000$ points let $m=N-1$ and let $u,v,t$ be the three pairwise inner products on an ordered triple of distinct points. Write $P_k^{(n)}$ for the normalized Gegenbauer polynomial in dimension $n$. Define

$$
W(u,v,t)=\sum_{k=0}^{36}Z_k(u,v)R^kP_k^{(15)}((t-uv)/R),
\qquad R^2=(1-u^2)(1-v^2).
$$

The expression at $R=0$ uses polynomial extension. Each $Z_k$ has the stored positive definite coefficient matrix in monomial degrees 0 to $36-k$. For a fixed root of a triple, the other points project to the orthogonal complement of the root. The addition formula there and the Schur product theorem show that $W$ is positive semidefinite on these points. The factors $R^k$ scale its rows and columns. Put $D(a)=W(a,a,1)$, $B(a)=\sum b_iP_i^{(16)}(a)$ and let $S$ be the average of $W$ over the three choices of root. Averaging over all ordered triples of distinct points gives nonnegative mean to

$$
 F=\frac{m-1}{m} S + \overline B+
     \frac{\overline D+B(1)}{m},
$$

where bars mean averaging over the three edges. Indeed, the diagonal $D$ comes from summing $W$ over the $m^2$ ordered pairs at each root. The $B$ terms sum over all pairs including the diagonal.

Each edge $t=x\cdot y$ also contributes a sum of the form

$$
 C(t,u,v)=\sum_i p_i H_i(t)\left(K_i(t)-(N-2)J_i(t,u,v)\right),
 \quad u=x\cdot z,\quad v=y\cdot z.
$$

Here $H_i$ are nonnegative piecewise linear hats, $p_i$ are the stored nonnegative prices divided by $2^{42}$, and the previous links together with the [new positive allowance](rank.md) and [additional directions](../tilt/README.md) specify the allowances $K_i$ and charges $J_i$. Each allowance bounds the sum of its charge over the other $N-2$ points. This is where the proof uses the separation of two different candidates for $z$ with $x,y$ fixed. The resulting sum over ordered triples is nonnegative.

The verifier establishes

$$
 F+C(t,u,v)+C(u,v,t)+C(v,t,u)+2^{-30}\le0
$$

on $[-1,1/2]^3$ subject to $1+2uvt\ge u^2+v^2+t^2$. The stored prices already absorb the factor $1/3$. Every triple in the code lies in this domain, so averaging gives a contradiction.

## Scope

This improves a local upper bound. The Barnes–Wall construction has 4320 neighbors. No sharp kissing number or packing density follows. The [transfer experiment](../plan.md) indicates that even a large gain on a weighted analogue would leave substantial work for the density problem.
## Independent reconstruction

[Second reader](independent.py) · [Comparison](6999/second.log)

~~~sh
python3 -SB independent.py 6999/neighbors_16.json.xz --compare
~~~

This recomputes positive definiteness by taking Schur complements from the opposite end of the matrices. It uses the explicit sum for each Gegenbauer polynomial and multiplies out $(t-uv)^a(1-u^2)^b(1-v^2)^b$ directly. The diagonal is constructed separately. Substitution of $3x/2-1$ followed by degree elevation gives the Bernstein tables. The rational bounds for projected codes use an independent expansion of the cubic, and a short search recomputes the adaptive slopes. All 52,444 input integers agree with the first reader. The [standalone verifier](cover.cpp) also checks the continuum inequality from this second reconstruction. It includes a test combining two upper polynomials at a change of slope.

## Earlier certificates

The [7026 certificate](7026/neighbors_16.json.xz) passed [full degree](7026/full.log) and [separate subdivision](7026/cover.log) with [independent reconstruction](7026/second.log).

The [7032 certificate](7032/neighbors_16.json.xz) passed [full degree](7032/full.log) and [separate subdivision](7032/cover.log) with [independent reconstruction](7032/second.log).

The [7034 certificate](7034/neighbors_16.json.xz) passed [full degree](7034/full.log) on 256,473 boxes and [the standalone check](7034/cover.log) on 6,199,016. [Input comparison](7034/second.log).

The [7037 certificate](7037/neighbors_16.json.xz) passed [full degree](7037/full.log) on 253,082 boxes, [the standalone check](7037/cover.log) on 5,441,224 and [the longer upstream replay without mixing](7037/calculation.log) on 25,002,508.

The [7044 certificate](7044/neighbors_16.json.xz) passes both checks. With the original subdivision and no combination at slope changes, the [longer replay](7044/calculation.log) passed on 41,435,493 boxes. The former limit of 24 million was too low. Reproduce this last check with `python3 -SB check.py --bound 7044 --jobs 8`. It took about 73 minutes here.

The [7057 certificate](7057/neighbors_16.json.xz) uses the sharper positive allowance. The upstream subdivision without the extra mixing test passed at [5,709,933 visits in full degree](7057/full.log) and [6,025,533 in the reduced version](7057/calculation.log). The [standalone subdivision](7057/cover.log) passed at 4,144,684 visits. [Input comparison](7057/second.log).

The [7091 certificate](7091/neighbors_16.json.xz) uses the original allowances with a higher visit limit. In the [upstream check](7091/calculation.log) 8,559,989 boxes suffice, with [8,353,370 at full degree](7091/full.log). The [standalone subdivision](7091/cover.log) uses 3,326,551. [Input comparison](7091/rebuilt.log).

The [7099 certificate](7099/neighbors_16.json.xz) passes without raising the visit limit. See the [original](7099/check.log), [full-degree](7099/full.log) and [standalone](7099/second.log) logs. The full-degree replay from a clean Git archive used 1,879,832 boxes with the same strict margin. It removes the optional reduction to quintics.

~~~sh
KISSING_FULL_DEGREE=1 python3 -SB check.py --bound 7099 --jobs 8
~~~

The 7091 and 7099 certificates use the original estimates.
