# Independent audit of the graph block bound

I found no gap in the interpolation, directed arithmetic or the radial
factor of the [graph block checker](../lead/paths/blocks.py) as of
commit `4c8dcc6` or the scaled update `d91a31b`. The finite input is
the orthogonal projection construction, formulas (54)–(56),
(77)–(81), and the dimension formula on p. 58 in
[*Ten Advances*, Ch. 2](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=57).
This audit takes that representation-theoretic input as given. See
[a34's independent Casimir calculation](../a34/casimir.md).

A stronger [interpolation theorem](interpolate.md) holds on all the
pilot supports checked here. It removes both additive error terms
by proving log convexity of the cost and concavity of the scaled
Rayleigh quotient in the logarithm of shifted dimension. A separate
[extension](many-rows.md) handles any fixed number of rows. The
[exact factor checks](many_rows.py) passed at 504 vertices and 1,133
undirected edges with one through seven ambient rows.

## Original dimension interpolation

The same ordered list of pairs is used to construct the trial and
to evaluate both endpoints. No trial smoothness in dimension is
required. For $h_i(n)$ the binomial in the product formula contributes
the $i$ shifts $-2$ through $i-3$. Including the prefactor gives
$i+1$ numerator factors. For $h_j(n-2)$ the first shift is $-4$.
The correction and the reciprocal of $h_k(n-1)$ each contribute one
more numerator factor. All shifts in $D_{ij}/d$ are at least $-4$.
Every denominator contributes nonnegative log curvature, so
$(\log(D_{ij}/d))''\ge -(i+j+4)/(l-5)^2$. Passing to
$2\log\sum v_{ij}\sqrt{D_{ij}/d}$ cancels the factor of two from the
square root, and the extra log-sum variance term is nonnegative.

For a retained directed edge, (81) has at most two dimension-dependent
numerator factors and two denominator factors. They too have shifts
at least $-4$. The positive and negative parts of the log derivative
are individually at most $2/(l-5)$ in magnitude, and the second
derivative is at most $2/(l-5)^2$. Averaging logs to obtain the
undirected edge preserves those bounds. Taking the weighted positive
sum adds a variance bounded by $4/(l-5)^2$. A positive lower bound
on the energy at either endpoint ensures at least one edge with
two positive weights throughout. The resulting second-derivative
bounds give the stated chord remainders with the correct signs and
the factor $1/2$ by convexity after adding or subtracting a quadratic.

## Radial gain

The spectral cap in [a34's theorem](../a34/blocks.md) follows from
(77), (81). In the decreasing horizontal probability use
$(i-k)(i+k+n-3)\le(i-j)(i+j+n-3)$, and in the decreasing vertical
probability use $k-j+1\le i-j+1$ and $j+k+n-4\le i+j+n-3$.
For the positive row test $2^{-(i+j)/2}$, increasing transitions cost
$1/\sqrt2$ and decreasing transitions $\sqrt2$. Their total mass is
at most one and the latter mass is at most $1/3$. Thus the full ratio
is at most $2\sqrt2/3<.95$. Detailed balance gives the same cap on
the symmetric Rayleigh quotient.

On the simplex $\sum \sqrt{D_i}v_i=1$ the maximizer of
$\|v\|^2(1-\lambda)^{-n/2}$ exists. Differentiating on its support
gives
$$
 ((J-sI)v)_i = \|v\|^2\delta\sqrt{D_i},\qquad
 s=\lambda-2(1-\lambda)/n,\qquad
 \delta=\lambda-s=2(1-s)/(n+2).
$$
The multiplier in the log objective is two by homogeneity. Off
the support $((J-sI)v)_i\ge0$ from nonnegativity. This step may
change $s$ dramatically. The geometric proof therefore needs to
allow $s\le 0$ at the maximizer, as in a34. Transfer back to the
given trial is valid since the claimed density bound is a positive
constant depending only on $n,d$ times the reciprocal objective.

For the Gram estimates let $G=\|K\|_{HS}^2$ and $H=(t-s)G$.
For either kernel apply the diagonal trace estimate of
[a34's finite proof](../a34/README.md) with arbitrary real scalar
weights. Each discarded term is a squared norm with those weights
inside the sum, so remains nonnegative even for signed weights.
The two constant terms are $g=d^2\|v\|^2$ and $g\delta$.
For $b=1-s$ and radii $r=Ru$ with $R=\sqrt{2/b}$ and
$\sqrt{\max(s,0)}<u<1$, put $f(r)=\sqrt{2-br^2}$ and $q=f(r)/r$.
On the whole interval $|f'|^2=bu^2/(1-u^2)\ge s$, and $f$ decreases.
Thus $(f(r)-f(r'))^2\ge s(r-r')^2$. Expansion yields $t\le s-qq'$ for distinct centers.
Hence $H+qq'G$ is nonpositive off the diagonal and dominates
$g(\delta\mathbf{1}\mathbf{1}^T+q q^T)$. The diagonal is
$gP(b+q^2)$. Projection onto $(1,1)/\sqrt2$ gives the weight
$$
 w(u)=\tfrac12\left(\sqrt{2/(n+2)}\,u+\sqrt{1-u^2}\right)^2.
$$
This weight is at most one by Cauchy–Schwarz. The averaging works
for arbitrary packings by first taking centers inside a ball and
integrating over the concentric ball enlarged by $R$.

The full interval contributes $(n+1)/(n+2)$ from the two squares
to the normalized integral $\frac{n+2}{2}n\int_0^1 w(u)u^{n-1}du$.
For the mixed term set $x=(n+1)/2$. The integral of
$u^n\sqrt{1-u^2}$ is $B(x,3/2)/2$. Log convexity of $\Gamma$ gives
$\Gamma(x+3/2)\le x\sqrt{x+1}\,\Gamma(x)$. Thus the normalized
integral over the truncated interval is at least
$$
 \frac{n+1}{n+2}
 +\frac{\sqrt\pi}{2}\frac{n}{n+1}\sqrt{\frac{n+2}{n+3}}
 -\frac{n+2}{2}(.95)^{n/2}.
$$
The last magnitude decreases for $n\ge1000$ by log differentiation.
The first two terms increase. [Rational checks](radial.py) give
lower bounds 1.883898985 at 1000 and 1.885062162 at 2000.
One can also replace 1.885 by
$1.886226-2.33/n-10^{-12}$ for $n\ge2000$, using
$\sqrt{(n+2)/(n+3)}\ge1-1/(2n)$.

## Arithmetic and reproduction

In the lead checker every edge is visited from both endpoints.
The first visit stores the exact forward numerator and denominator,
the second takes the integer square root of the floored scaled
product. Since the tested integers are nonnegative, rounding every
edge down gives a lower bound for the energy. The harmonic
binomials, rank, logarithms, exponentials and powers in the checker
use Arb. Normalization uses the integer sum of squares. A float is
used for proposing the printed endpoint data, but the strict Arb
comparisons recheck it. The final printed decimal is likewise
checked by a strict interval comparison. Assertions must stay enabled.

[check.py](check.py) uses the lead trial proposal as an untrusted
source of integers and independently recomputes the two endpoint
tests and all printed density bounds. It uses 80-bit integer
floors of factored undirected weights, exact binomial differences
for the rank, and a positive binomial recurrence with upward
rounding for the two harmonics. Decimal arithmetic uses 44
significant digits. Correctly rounded square roots, logarithms
and exponentials move one representable number outward. Integer
powers use repeated squaring with upward rounding. The original
parameters and the [stronger formulas](strong.py) are both supported.
The optional `--table` takes a CSV with columns `dimension,upper`
for checking against published targets. The default compares to
freshly generated targets.

Run from the repository root with the applicable CSV paths.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 18 venv/bin/python -B sprint/a53/radial.py
taskset -c 18 venv/bin/python -B sprint/a53/many_rows.py
taskset -c 18 venv/bin/python -B sprint/a53/check.py --mode both sprint/lead/paths/blocks.csv
taskset -c 18 venv/bin/python -B sprint/a53/strong.py sprint/lead/paths/blocks.csv
taskset -c 18 venv/bin/python -B sprint/a53/compare.py
```

The combined input at `1f236b2` matches the six [pilot fragments](index.log)
byte for byte after removing repeated headers. For the original
linear interpolation see [early dimensions](early.log) and
[dimensions 2800–32768](replay.log). The latter run used the earlier
verifier with exact integer harmonic dimensions, before replacing
that step by the faster upward recurrence.
For the scaled interpolation see [dimensions 2000–32768](scaled.log).
Both methods are checked together on the [remaining blocks](upper.log).

The [comparison](compare.py) evaluates every row without solving for
the trial again. The baseline outputs matched all 63,537 strings
in the initial table. The scaled outputs matched all 63,537 strings
generated by the updated lead checker, as recorded in
[active.log](active.log). The [expected CSV digest](compare.log)
uses the header and LF line endings of the lead checker.
There were **61,715 strict decreases**,
one in every block interior. All block endpoints stayed fixed.
The smallest ratio of new to old printed values was about 0.543667
in dimension 65,222. Seven additional dimensions in the overlap beat
the a06 table. See also [the interval comparisons](strong.log) of
the formulas before outward printing.
