# Mean degree with two cutoffs

[Contact case](README.md) · [Data](bands.json) · [Exact check](verify_bands.py) · [Second check](redo_bands.py)

Let the minimum distance in dimension 16 be at least two. At any center
take any $n>0$ of its neighbors at squared distance at most $4+\delta$.
Mark pairs of these neighbors at squared distance at most $4+\omega$.
Write $d_i$ for their degrees in this graph and $k$ for the mean degree.

**Theorem.** For each row $1000\delta,1000\omega,N,h,K,\text{row}$ of
the data, let $A,\eta$ be the final two entries of the row divided by
$10^{12}$. Then
$$
  k+\frac{A}{n}\sum_i(d_i-h)^2 < K+\eta(n-N).
$$
This holds for all $n$, with $\eta=0$ if $N=0$. One can also mark
any subset of the indicated pairs. The full list of constants is in
the [log](check.log). In particular the following bounds for $k$
hold without any further assumptions on the packing. These use either
$\eta=0$ or the existing [shell estimates](../../angular/soft/shell/README.md)
for $n$, using the estimate through 4.01 also for 4.003 to 4.008.

| $4+\delta$ | $4+\omega$ | size bound used | $k$ strictly below |
|---:|---:|---:|---:|
| 4.002 | 4.002 | none | 529.69 |
| 4.002 | 4.002 | 7031 | **522.12** |
| 4.003 | 4.003 | 7161 | **526.94** |
| 4.005 | 4.005 | 7161 | 528.87 |
| 4.008 | 4.008 | 7161 | 531.78 |
| 4.01 | 4.01 | none | 545.44 |
| 4.01 | 4.01 | 7161 | **533.73** |
| 4.04 | 4.04 | 7670 | **574.97** |
| 4.002 | 4.01 | 7031 | 526.30 |
| 4.01 | 4.002 | 7161 | 529.46 |
| 4.01 | 4 | 7161 | 528.39 |

In particular if $T_{\delta,\omega}$ counts ordered triples of
distinct sites with squared lengths through $4+\delta,4+\delta,4+\omega$
respectively, and $X_\delta$ counts ordered pairs through $4+\delta$,
then $T_{\delta,\omega}\le K X_\delta$ for the table. These inequalities
hold in any finite packing or per cell of a periodic packing. The
quadratic and linear savings can both be retained.

## Two projections

Put $a=1/2-\omega/8$ and $c=1-2/(4+\delta)$. The angular products
of the unit directions at the center are at most $c$ by separation,
and those on marked edges are at least $a$. Indeed for fixed opposite
squared length the cosine increases with either leg here when the
opposite square is at least four. This follows by differentiation
since the two squared legs differ by at most .04. The proof below
works for every such marked spherical code.

First, the neighbors along marked edges of any vertex can be projected
perpendicular to it and normalized. A pair with original product $t$
then has product
$$
 s'=\frac{t-uv}{\sqrt{1-u^2}\sqrt{1-v^2}}
 \quad\text{for some }a\le u,v\le c .
$$
The partial derivative in $u$ has the sign of $ut-v<0$, and similarly
in $v$. Thus $(t-c^2)/(1-c^2)\le s'\le (t-a^2)/(1-a^2)$.
This interval need not be trimmed to $[-1,1]$ in the polynomial check.

Second, fix a pair with product $t$ and count its $m$ common marked
neighbors in the spherical code. For $t=-1$ there are none. Otherwise
on the unit bisector of the pair and on its normalized difference a
common neighbor has coordinates $S_i,T_i$ with
$$
 S_i\ge\sqrt{L},\qquad |T_i|\le\sqrt D,\qquad
 L=\frac{2a^2}{1+t},\quad D=\frac{(c-a)^2}{2(1-c)} .
$$
Projecting the sum on the bisector gives $m^2 L\le m+m(m-1)c$.
Hence $m\ge j$ implies $t\ge\theta_j=2a^2j/(1+(j-1)c)-1$.
This gives 0 before $\theta_1$ and the bound $j$ on
$[\theta_j,\theta_{j+1})$ for $1\le j<15$.

Before $Y=2a^2/(c+D)-1$, the components perpendicular to both
directions have strictly negative pair products, bounded by
$c+D-L<0$. There are at most 15 by affine independence in dimension
14, so use 15 on $[\theta_{15},Y)$. For $t\ge Y$ we use a spherical
bound on those perpendicular components after normalization. The
following inequality is checked for each row and follows also by
using $.495\le a\le.5\le c\le.505$.
$$
 c+D<(1-D)\sqrt{2a^2/(1+c)}.
$$
A zero component forces $m=1$, since its $S_i$ is at least
$\sqrt{1-D}$ and the product with any other point would exceed $c$.
For a pair of components with nonnegative product, the normalized
product is at most
$$
 \frac{c+D-S_iS_j}{\sqrt{1-D-S_i^2}\sqrt{1-D-S_j^2}}
 \le \frac{c+D-L}{1-D-L}=s.
$$
The numerator on the left must be nonnegative, giving
$S_i,S_j\le(c+D)/\sqrt L<1-D$. The derivative in $S_i$ has the
sign of $(c+D)S_i-(1-D)S_j<0$. This proves both inequalities.
Since $s\ge0$, negative products obey the same final bound.

Use the [cubic and quartic tests](README.md) in dimension 14 at $s$.
The resulting bounds for $m$ are
$$
 U_3=\frac{14(1-s)(2+15s)}{1-14s^2}\quad(Y\le t\le1/3),
 \qquad
 U_4=\frac{28(1-s)(1+16s)}{1+2s-16s^2}\quad(1/3\le t\le c).
$$
Here $s$ increases with $t$. We check $0\le s\le.22$ for the cubic
and $.2\le s\le.27$ for the quartic. In these ranges the denominators
are positive. For the cubic, $b=(1+s)/(1+14s)>.29$, and
$b^2-2bs+3/16\ge3/16-s^2>0$. For the quartic,
$.23<b=1/(16s)\le5/16$, so the quadratic coefficient is positive
and the degree-one sign follows from $2bs=1/8$ and
$(3/16)(2b+1-s)>1/8$. Thus all the zonal signs still hold.

## Polynomial check

Let $B$ have the eight coefficients and $C$ the five coefficients
of a data row, all divided by $10^{12}$, in the normalized zonal
bases starting at degree one in dimensions 16 and 15 respectively.
Put $W=1+C(1)+(1-2h)A>0$. The verified inequality is
$$
 B(t)+m\big(A+C(s')\big)+W\mathbf1_{t\ge a}<\eta
$$
throughout $-1\le t\le c$, the stated interval for $s'$, and
$0\le m\le U(t)$, the bound above. This also covers any choices
of different $s'$ for the $m$ summands by averaging. At discontinuities
we check both closures. Endpoints in $m$ suffice, then we check
all six coefficients of the slack in the degree-five Bernstein
basis on the $s'$ interval. They are polynomials of degree at most
ten in $t$ after clearing the positive denominators. The two
implementations use different zonal, projection and interpolation
formulas. The argument summing over vertices is exactly as in the
[contact case](README.md), since $W$ is positive even on an
unmarked pair with $t\ge a$.

~~~sh
set -eo pipefail
python -IB verify_bands.py | diff -u check.log -
python -ISB redo_bands.py | diff -u redo.log -
~~~

The first needs python-flint, the second just the standard library.
The optional numerical refit uses NumPy and SciPy via
`python fit_range.py new.json`. The [profile](profile_bands.log) compares
the inequalities with old numerical multipliers. It is not a packing
or a proof of a density improvement.
