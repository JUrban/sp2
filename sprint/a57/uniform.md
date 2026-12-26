# An explicit cube-root correction in every dimension

For **all integers $n\ge1$**, all packings of equal balls satisfy
$$
 \boxed{\displaystyle
 \Delta_n < (e/(2\pi))^{n/2}\exp(2.98\, n^{1/3}).}
 \tag{1}
$$
Through $2\cdot10^{12}$ this uses only spherical representation
graphs, with a single stabilizer type in each graph. For larger
dimensions it follows immediately from the stronger [product-packet
theorem](../a55/product.md). That theorem is a separate input for
the infinite range of (1). The finite thresholds below have no
such dependency.

The [single-type argument](README.md) also extends to scaled profiles
in every dimension beyond a fixed starting point. With more than one
stabilizer type, [the matrix graph bound](mixed.md) removes a
logarithmic cost from these profiles. In particular
$\Delta_n<2^{-rn}$ for each of the following exponents and **all**
$n$ at or above the given threshold, by graph arguments alone.

| $r$ | Threshold | $p$ |
|---|---:|---:|
| .601 | 44,700 | 2 |
| .602 | 76,200 | 3 |
| .603 | 168,600 | 3 |
| .604 | 1,082,000 | 4 |
| .6041 | 1,654,000 | 4 |
| .6042 | 3,014,000 | 4 |
| .6043 | 8,411,000 | 5 |
| .60435 | 23,270,000 | 5 |
| .60439 | 238,940,000 | 6 |
| .604395 | 622,500,000 | 7 |
| .6044 | 19,980,000,000 | 9 |
| .6044005 | 865,300,000,000 | 9 |

The table is deduced from
$$
 \log\Delta_n < -R n\log2+C n^{1/3}+B+D\log(n/n_0),\qquad n\ge n_0,
 \tag{2}
$$
with these constants. The correction divided by $n$ decreases whenever
$B>D\ge0$ and $C>0$.

| $p$ | $n_0$ | $R$ | $C$ | $B$ | $D$ |
|---|---:|---:|---:|---:|---:|
| 2 | 30,000 | .604195758726 | 2.761194 | .957 | 0 |
| 3 | 75,000 | .604385126618 | 2.760130 | 8.923 | .5 |
| 4 | 1,000,000 | .604398862051 | 2.760043 | 15.634 | 1 |
| 5 | 8,300,000 | .604400309907 | 2.760043 | 23.475 | 0 |
| 6 | 100,000,000 | .604400505310 | 2.760038 | 27.167 | 0 |
| 7 | 500,000,000 | .604400536864 | 2.760032 | 32.374 | 0 |
| 8 | 2,500,000,000 | .60440054271398 | 2.760032 | 37.547 | 0 |
| 9 | 10,000,000,000 | .60440054392513 | 2.760032 | 43.080 | 0 |

## Scaling the ambient profile

Use the notation of the [single-type proof](README.md).
Start with lengths $L,w_i$ from `samples` in [uniform.py](uniform.py),
the same row ratios as before, and use $t=\sqrt{n/n_0}\ge1$.
Replace $L$ by $t^{2/3}L$ and the $w_i$ by $t w_i$.
Let $E_0=U+\tfrac12\log(Z/2)$ and
$$
 A_0=LT_0+\frac{n_0 K_0}{2L^2 Z}\sum_i F_i u_i^2 .
$$
Let $S_0$ be the log bound at $n_0$ returned by
[check.py](check.py) at zero rate. The resulting bound is
$$
 nE_0+t^{2/3}A_0+S_0-n_0E_0-A_0+(p-2)\log t.
 \tag{3}
$$
Indeed, $m\ge t^2 m_0$. Support widths $B_i$ grow by at most $t$.
All the label intervals from $n_0$ still suffice. For an upper
endpoint this uses $B_i\ge2(d_i-1)$ at $n_0$, checked in
`formula`, so $(tB_i+1-d_i)/t^2\le B_i+1-d_i$.
Lower endpoints are immediate. For $n_0<10000$ apply exactly the
same proof since [the radial theorem](../a34/blocks.md) starts at
1000. All the weight and interlacing tests are repeated at $n_0$.

In the cost bound $\tau$ grows by $t^{2/3}$.
The term $S^2$ from the lattice sum grows by a factor at most
$t^{p-3}$. Its longitudinal factor scales as $t^{-2}$, and
$\sin(x/t)\ge\sin(x)/t$ bounds the increase from each squared
transverse factor by $t$. The term $-\tfrac12\log m$ supplies
$-\log t$ and the radial term increases by at most $2\log t$.
The total is at most $(p-2)\log t$. The remaining cost corrections
do not increase.

The angular kinetic loss multiplied by $n$ scales by $t^{2/3}$
in the longitudinal direction and is constant in the transverse
directions. The remaining linear error has a factor scaling as
$t^{-4/3}$ and its associated longitudinal distance grows by at
most $t^{2/3}$. For the quadratic error, each coordinate variance
grows by at most $t^2$, compensated by $1/m$ since $n/m$ decreases.
Every denominator used in bounding the log remainders is bounded
using the original $n_0$ data. This proves (3).

## Scaling the stabilizer box

For the rows $p\ge5$ of (2) use [mixed.py](mixed.py) for $S_0$
and apply the same argument with the [mixed estimate](mixed.md).
Retain $R_1$, multiply the other radii $R_j$ by $t$ and replace
each stabilizer half-width $M_j$ by $\lfloor M_j t\rfloor$.
The first stabilizer row is again set by rounding. The displacement
bounds $N_j$ and operator bounds $D_j$ grow by at most $t$.
The label intervals remain valid since $N_j\ge2 f_j$ at $n_0$.
In the dimension error the term involving $(f_j+N_j)^2/m$
is therefore still bounded at $n_0$. The linear error $D_2$
increases by at most $(t-1)\delta$ where
$$
 \delta=\sum_{j\ge2}|h(b_j)-c_jh(b_1)|N_j.
$$
This can be charged to the coefficient of $n$ by adding $\delta/n_0$
to $E_0$ in the leading term $nE_0$ alone.
The extra angular term from $G_1$ is controlled by the unchanged
$R_1$. The second-derivative norms $H_i'$ decrease at least as
$t^{-4/3}$ while $U_i$ grows by at most $t$. In the quadratic
operator errors each product of two displacement bounds, or one
displacement and a square root of a variance, grows by at most
$t^2$. Again $1/m$ compensates for this.

For one growing radius $R_j$ define $f(x)=2x(1-x^2/3)^2$.
Writing $a=\lfloor M_jt\rfloor$ and $x=(a+1/2)/(tR_j)$, the
individual factor in the gain satisfies
$$
 (2a+1)\left(1-\frac{a(a+1)}{3(tR_j)^2}\right)^2
 \ge tR_j f(x),\qquad
 \frac{M_j-1/2}{R_j}\le x\le\frac{M_j+1/2}{R_j}.
$$
The interval lies in $(0,1)$, where $f$ has only one stationary
point, a maximum. Let $L_j$ be $R_j$ times the smaller endpoint
value of $f$. Thus the gain increases from its nominal value at
$n_0$ by at least $(p-2)\log t-\epsilon$, with
$$
 \epsilon=\sum_{j\ge2}\log\left(
 (2M_j+1)\left(1-\frac{M_j(M_j+1)}{3R_j^2}\right)^2/L_j\right).
$$
Consequently one may delete the log term from (3) and add
$n\delta/n_0+\epsilon$ instead. This proves (2) after
[the directed checks](uniform.py) of the stated rounded constants.

## Checking the cube-root bound

For $5000\le n\le2\cdot10^{12}$ use (3) for the 12 single-type
profiles `simple` in [uniform.py](uniform.py). On each interval,
compare (3) with the log of (1) at both endpoints. In the variable
$y=n^{1/3}$ the difference is convex since
$$
 2(E_0+\tfrac12\log(2\pi/e))n_0>(p-2)/2,
$$
also checked. This covers the full range. The worst endpoint
constant is less than $2.97981$ at 50,000.

For $1\le n\le127$ use the minimum of 1 and $2n\cdot2^{-n/2}$.
The second bound follows by projection to directions in a ball of
radius $\sqrt2$ and the bound of $2n$ on the number of unit vectors
with nonpositive pairwise inner products. For the latter, sum the
squared entries of their Gram matrix. This sum is at most twice
the number of vectors by $u^2\le-u$ on $[-1,0]$ and nonnegativity
of the sum of all entries. Trace Cauchy–Schwarz gives the bound.

For $128\le n<5000$ the direct verifier [finite.py](finite.py)
checks a suggested nonnegative integer vector in each dimension,
with the [two-row dimensions](../a34/casimir.md) and edges rounded
down to multiples of $2^{-64}$ by integer square roots. The ambient
weights here may have zeros or weak interlacing, covered by the
same Casimir calculation. Below 1000 use [annular projection](../a34/README.md)
at the lower Rayleigh estimate $q$ shifted to $q-2(1-q)/n$.
From 1000 use the [radial gain](../a34/blocks.md).
The worst checked constant in this range is below $2.796$.

## Replay

From the repository root with python-flint run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 10 venv/bin/python -B sprint/a57/finite.py
taskset -c 10 venv/bin/python -B sprint/a57/uniform.py
~~~

These commands verify the numerical parts through $2\cdot10^{12}$
of (1), and all rows and thresholds of (2). The cited
[product-packet theorem](../a55/product.md) finishes (1) separately.
