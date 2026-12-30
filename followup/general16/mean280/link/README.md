# Mean touching degree without any distance gaps

[Two moving cutoffs](bands.md) · [Earlier theorem with two gaps](../sphere.md) · [Coefficients](rates.json) ·
[First check](verify_rate.py) · [Second check](second.py)

Take $n>0$ unit vectors $X$ in $\mathbb R^{16}$ with distinct products
at most $1/2$. Join two vectors if their product is exactly $1/2$.
Write $d_i$ for the degrees and $k$ for their mean. In particular
this graph is the contact graph inside any contact star after scaling.

**Theorem.** Each row of the table gives the inequality

$$
 k+\frac{a}{n}\sum_i(d_i-h)^2 < K+\eta(n-N).
$$

For the row with $N=0$ the right side is simply $K$. All decimals
are exact. Each inequality holds for all $n$, even $n>N$.

| $N$ | $h$ | $K$ | $a$ | $\eta$ |
|---:|---:|---:|---:|---:|
| 0 | 526 | 525.85 | .00104374806 | 0 |
| 6999 | 519 | 519.28 | .00070716141 | .02965697818 |
| 6934 | 517 | 517.35 | .00070916739 | .02974110410 |
| 4320 | 432 | 432.29 | .00090727760 | .03756115211 |
| 1386 | 280 | 279.94 | .00149294692 | .07053107882 |

Thus the unconditional mean degree is below 525.85 by an elementary
univariate argument. Using the [6999 kissing certificate](../../angular/record/README.md)
it is below **519.28**. The first and fourth rows do not depend on
that certificate. A counterexample to the conjectured 280 bound
on one contact sphere must have at least 1387 points. The
[example allowing 453.49](../../edge/barrier/contacts.md) fixes
only a first moment of the contact count. Here $n$ is the actual
size of a star.

In any finite packing, sum the second row times $n$ over the centers
of its nonempty contact stars. The mean number of common contacts per
ordered contact, if defined, is below 519.28. There is also the
stated quadratic deduction for variations from 519, as well as a
deduction proportional to the contact-weighted mean shortfall from
6999. This improves the use of the [533 pointwise bound](../../angular/soft/wedge/joint/contacts.md)
for this average. An individual contact is still allowed more than
519. A bound for the average over **exact** contacts alone does not
improve the density bound.

## How many common neighbors can a pair in the star have?

For distinct $u,v\in X$ put $t=u\cdot v$. Let $m_{uv}$ count
common neighbors in $X$. We have $0\le m_{uv}\le U(t)$, where the
following expressions apply on successive intervals. At any jump
use the larger permitted value at the jump itself.

| Range | $U(t)$ |
|:---|---:|
| $t<-1/2$ | 0 |
| $-1/(j+1)\le t<-1/(j+2)$ for $1\le j\le14$ | $j$ |
| $-1/16\le t<0$ | 15 |
| $0\le t\le1/3$ | $14(1+t)(2+19t)/(1+4t-10t^2)$ |
| $1/3<t\le1/2$ | $28(1+t)(1+18t)/(1+6t-8t^2)$ |

Every common neighbor has product one with $u+v$. Thus $t\ge-1/2$
if any exist, and at most one exists at equality. For $t>-1/2$
their common projection onto the span of $u,v$ is
$(u+v)/(2+2t)$. Normalizing the remainders gives unit vectors
in dimension 14 with products at most $s=t/(1+2t)$.
If $s<0$, the squared norm of the sum gives
$m_{uv}\le1-1/s=-1-1/t$. Also there can be at most 15 by affine
independence. In an affine dependence the positive and negative
parts give equal vectors whose inner product would be negative.

For $s\ge0$ use the elementary spherical linear program. On the first
positive interval take
$f(x)=(x-s)(x+b)^2$ with $b=(1+s)/(1+14s)$.
On the second use $f(x)=(x+1)(x-s)(x+b)^2$ with $b=1/(16s)$.
Both are nonpositive on $[-1,s]$. Their constant Gegenbauer
coefficients are
$$
 f_0=\frac{2b-s}{14}-s b^2,\qquad
 f_0=\frac{3/16-s+2b(1-s)+(1-14s)b^2}{14}
$$
respectively. They are positive, as is also seen from the displayed
positive formulas for $f(1)/f_0=U(t)$ by substitution. The
denominators are concave and positive at both endpoints. All
nonconstant coefficients are nonnegative. For the cubic the
degree-two and degree-one signs are those of $2b-s$ and
$b^2-2bs+3/16$, using $s\le1/5$ and $b\ge 6/19$.
For the quartic $1/5\le s\le1/4$, $1/4\le b\le5/16$.
The degree-three sign is positive, the quadratic monomial
coefficient $b^2+2b(1-s)-s$ is positive, and the degree-one
sign is that of
$b^2(1-s)-2bs+(3/16)(2b+1-s)>0$.
Summing $f$ over all ordered pairs gives $m_{uv}^2 f_0\le
m_{uv} f(1)$ by harmonic addition. At $t=1/3$ we use the cubic.

## Combining the two spherical programs

Let $Z_j^{(d)}$ be the normalized zonal polynomial on the unit
sphere of $\mathbb R^d$, with $Z_j^{(d)}(1)=1$. Read each row of
the data after $N,h,K$ as eight coefficients $b_i$, five $c_i$
and $a,\eta$, all in units of $10^{-11}$. All are nonnegative. Set

$$
 B(t)=\sum_{j=1}^8 b_j Z_j^{(16)}(t),\qquad
 C(t)=a+\sum_{j=1}^5 c_j Z_j^{(15)}((4t-1)/3),\quad
 L=1+\sum c_j+(1-2h)a .
$$

Write $\langle f\rangle=n^{-1}\sum_{u\ne v} f_{uv}$ over ordered
distinct pairs. The exact checks give

$$
 B(t)+m C(t)+L\mathbf1_{t=1/2}<\eta
 \quad(-1\le t\le1/2,\ 0\le m\le U(t)),
 \qquad \sum b_j+a h^2+(N-1)\eta<K .
$$

Indeed both endpoints in $m$ suffice. After multiplication by
the positive denominators the required signs are univariate
polynomial tests of degree at most ten.

By harmonic addition $\langle B\rangle\ge-\sum b_j$.
At each vertex project its neighbors perpendicular to that vertex
and normalize. Their products are $(4t-1)/3$ where $t$ is the
original product. The zonal inequalities in these projected
sets, summed over the vertex, give

$$
 \langle m(C-a)\rangle\ge-k\sum c_j .
$$

Here $\langle m\rangle=n^{-1}\sum_i d_i(d_i-1)$ by counting paths
of two edges. Add these estimates to get
$$
 \langle B+mC\rangle +L k\ge
 k + \frac{a}{n}\sum_i(d_i-h)^2-\sum b_j-a h^2 .
$$
The strict upper bounds above now give the claim, also for the
empty sum of distinct pairs when $n=1$.

## Exact checks

~~~sh
set -eo pipefail
python -IB verify_rate.py | diff -u verify_rate.log -
python -ISB second.py | diff -u second.log -
~~~

The [first log](verify_rate.log) uses python-flint polynomials
and a Möbius map from each interval to the positive ray.
The [second log](second.log) uses just the standard library,
the binomial Gegenbauer formula, Newton interpolation at
rational nodes and Bernstein subdivision. The
[optional numerical search](search.py) uses SciPy and NumPy.
Run it with a new output filename to refit the coefficients.
The checks depend only on the data, with no numerical optimization.
