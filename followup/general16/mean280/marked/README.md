# Cyclic tests on marked spherical neighborhoods

[Six-page proof](../degrees.pdf) · [LaTeX](../degrees.tex) · [Full reproduction](../degrees.sh)

[First verification](check.sh) · [Log](check.log) · [Common-neighbor cap](../link/bands.md) · [One-variable argument](../link/README.md)

Consider a packing of unit balls in sixteen dimensions. At a single center
take all its neighbors up to squared distance $4+h$. Within this set join
two sites if their squared distance is at most $4+h$. The following
bounds hold for the mean degree $k$ whenever the set is nonempty. They
hold as well for any nonempty subset of those neighbors.

| $4+h$ | $N$ | previous mean bound | new mean bound | certificate |
|---:|---:|---:|---:|:---|
| 4 | 6999 | 519.28 | **512.997** | [0](0.json) |
| 4.002 | 7031 | 522.12 | **516.997** | [2](2.json) |
| 4.01 | 7161 | 533.73 | **525.195** | [10](10.json) |

All the mean bounds are strict. We use the [6999 bound](../../angular/record/README.md)
and [its two extensions](../../angular/soft/shell/README.md) for the
number $N$ of possible neighbors. In fact we prove the following
spherical statement independently of these size bounds.

**Theorem.** For the indicated $N,h$, let $X$ consist of $1\le n\le N$
unit vectors in $\mathbb R^{16}$ with distinct pairs having product at
most $c=1-2/(4+h)$. Count all pairs with product at least $a=1/2-h/8$
as edges. Then the mean degree is less than the number in the fourth
column.

The application follows by taking unit directions at the center as
in the [two-cutoff argument](../link/bands.md). Angular marking may
count extra pairs. Adding over centers gives the same bound on the
mean number of common neighbors per ordered edge, in any finite or
periodic packing with this distance cutoff. These estimates concern
averages. They give no new bound for any particular edge. The proposed
[517.4 density application](../../response/README.md) requires weights
all the way to squared distance six.

## The criterion

For a distinct product $t$ write $e(t)=\mathbf1_{t\ge a}$. Let $U(t)$
be the upper bound on the number of common marked neighbors of this
pair in $X$ from the [two-projection proof](../link/bands.md). Use
both cutoffs equal to $4+h$. Let $R(t)\ge0$ be a price for one such
common neighbor. Let $B(t)$ be a nonnegative linear combination of
normalized zonal polynomials of positive degree in dimension sixteen.
Choose a scalar $\eta\ge0$. Use a positive semidefinite matrix
$$
 \begin{pmatrix}g&v^\top\\v&G_0\end{pmatrix}
$$
and positive semidefinite matrices $G_j$ for $1\le j\le d$. With
$T_i$ the first-kind Chebyshev polynomials, use the column
$$
 b_j(t)=(6e(t),T_0((4t+1)/3),\ldots,T_{d-j}((4t+1)/3))^\top .
$$

Write $P_j$ for the normalized zonal polynomial in dimension fifteen.
Let $H=(1-y^2)(1-z^2)$ and define the kernel
$$
 F(x;y,z)=\sum_{j=0}^d b_j(y)^\top G_j b_j(z)
 H^{j/2}P_j\big((x-yz)/\sqrt H\big).
$$
Use polynomial continuation at $H=0$, keeping the flags fixed. Define
$$
 D(t)=e(t)+B(t)-\eta+F(1;t,t)-2v^\top b_0(t)+U(t)R(t).
$$
We require
$$
\begin{aligned}
 D(t)&\le0,\\
 \sum_{\mathrm{cyc}}[D(x)+(N-2)(F(x;y,z)-R(x)e(y)e(z))]&\le0.
\end{aligned}
$$
The first test covers $t\in[-1,c]$. In the second,
$x,y,z\in[-1,c]$ and $1+2xyz\ge x^2+y^2+z^2$.

**Conclusion.** With these conditions
$$
 k\le g+B(1)+(N-1)\eta.
$$

**Proof.** By convexity we can replace $N$ by $n$ in the second
test when $n\ge3$, interpolating with the sum of the three diagonal
tests. For each distinct ordered pair $u,w$ write $t=u\cdot w$.
Sum the three-site inequality over ordered triples of distinct sites,
then divide by $3(n-2)$. The diagonal term becomes $\sum_{u\ne w}D(t)$
and the other term becomes
$$
 \sum_{u,w,p\ \mathrm{distinct}}
 \left[F(t;u\cdot p,w\cdot p)-R(t)e(u\cdot p)e(w\cdot p)\right].
$$
The same sum is nonpositive when $n=2$ by just the first test.
For each fixed pair the total price term is nonnegative by
$m_{uw}\le U(t)$, where $m_{uw}$ counts its common marked neighbors.
Thus we may remove the prices.

Now fix $p$. Projecting all other sites perpendicular to $p$, the
addition theorem gives nonnegative sums of the separate positive
harmonic degrees in $F$, upon restoring the diagonal $u=w$.
The degree-zero term plus the linear term in $v$ and a single copy
of $g$ is the quadratic form of the first block on
$(-1,\sum_{u\ne p} b_0(u\cdot p))$. Hence the kernel and linear
terms together are at least $-ng$. The zonal sum in $B$ is at least
$-nB(1)$ by restoring its diagonal. The marked count is $nk$ and
the constant term is $-n(n-1)\eta$. This proves the claimed bound.
For $n=1$ the left side vanishes.

## Coefficients and checks

The files give $1000h$ twice as leg and side and store $N$.
Divide all other entries by the common unit. The list $B$ starts
at degree one. Each matrix is stored as a square factor $L$ and
means $LL^\top$ after division of $L$ by that unit. The first
matrix includes $g,v$. All three instances have $d=13$.

Use the constant price in the marked field when $e(t)=1$. On
the unmarked interval interpolate the knots field linearly
over the sorted union of

* the 18 equally spaced points from $\theta_1$ to $1/4$ inclusive,
* $\theta_1,\ldots,\theta_6$ and $\theta_{11},\ldots,\theta_{15},Y$,
* $-.04,.135,.18,.196,.24,.31,.39,.45,a$.

The letters $\theta_j,Y$ have the meanings in the cap proof.
Use zero before the first knot. Both closed limits are checked at
$a$, with their respective flags. At the jumps of $U$, use the
larger value allowed by the closed pieces.

Run from this directory with python-flint and a C++20 compiler
supporting OpenMP and signed 128-bit arithmetic. No numerical solver
is used.

~~~sh
set -eo pipefail
SANITIZE=1 bash check.sh 4 | diff -u check.log -
~~~

[Polynomial construction](build.py) · [Box check](boxes.cpp)
## Two verification paths

Run the second check with the same dependencies as the first.

~~~sh
set -eo pipefail
bash audit.sh 5 | diff -u audit.log -
~~~

[Independent reader](audit.py) · [Full-degree subdivision](full.cpp) · [Log](audit.log) · [Verification details](verification.md)

The first run computes the polynomial coefficients and upper lines.
The second recomputes all the polynomial coefficients from the certificates
using a different expansion. It uses the proposed subdivision of the
one-variable price terms and checks every proposed upper line. It then
combines the terms and verifies the sign throughout the domain by a
different subdivision. Both runs use the same mathematical criterion
and the same rational witnesses. Checks are internal to this project.

[Optional numerical replay](search/README.md) · [Density test](density/README.md)
