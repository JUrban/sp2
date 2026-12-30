# Weighted kissing bounds in sixteen dimensions

**[Weighted kissing bounds in sixteen dimensions](tapers.pdf)** · [Source](tapers.tex)

[Six-page mathematical reduction](../direction.pdf) · [Sharp projection theorem](../rank.md) · [Three-angle criterion](../directions.md)

At any center of any 16-dimensional unit ball packing, sum
$(1-x/h)_+$ over the other centers at squared distances $4+x$.
The table gives strict upper bounds $N$ for this sum.

| $h$ | $N$ | Data | First verification | Second verification |
|---:|---:|:---|:---|:---|
| $1/8$ | 7040 | [Input](eighth/certificate.json.xz) | [Passed](eighth/check.log) | [Passed](eighth/audit.log) |
| $3/20$ | 7045 | [Input](twentieths/certificate.json.xz) | [Passed](twentieths/check.log) | [Passed](twentieths/audit.log) |
| $1/5$ | 7070 | [Input](fifth/certificate.json.xz) | [Passed](fifth/check.log) | [Passed](fifth/audit.log) |

Apply the directional inequality for all weights, then Proposition 4
of the paper. All four sectors have passed for each row.
This is a computer-assisted proof draft, pending outside review.

For the first verification of the last row run `bash check.sh fifth 6`. This uses
a standard Python installation and a C++20 compiler with OpenMP and
128-bit integers. The check log is from
`DOUBLE=1 SANITIZE=1 bash check.sh fifth 6`, which also compares the
second reader and uses the undefined behavior sanitizer. Change
`fifth` to `eighth` or `twentieths` for the other rows.

## Format

The compressed JSON has integer fields for $N$ and the numerator and
denominator of $h$. The list **b** gives 72 nonnegative coefficients
for normalized Gegenbauer polynomials of degrees 1 through 72 in
dimension sixteen. The list **Y** has upper triangles of 37 positive
definite matrices indexed by $k=0,\ldots,36$. Both lists are in units
of $2^{-232}$. At a product $t$ set
$$
 z=\min(t,1/2),\qquad \beta=(8/h)(t-1/2)_+,\qquad
 X_k(t)=(1,z,\ldots,z^{36-k},\beta,\beta^2)^\top.
$$
Use the kernel
$$
 W(t;u,v)=\sum_{k=0}^{36}X_k(u)^\top Y_k X_k(v)\,
 R^k P_k^{(15)}((t-uv)/R),
 \qquad R^2=(1-u^2)(1-v^2).
$$
Use polynomial continuation at $R=0$. Projection perpendicular to a
root, the addition theorem for spherical harmonics and the Schur
product theorem give the required positive semidefinite kernel.

Divide the cyclic sum in Proposition 4 of the paper by three, and add
$2^{-30}$. The charge terms after this division are specified by
**tilt**. Each row gives integers $(d,i,p,q,w)$ and contributes the
price
$$
 2^{-42}w\,(1-|dt-i|)_+
$$
times $K-(N-2)J$ in each of the three positions. Here $P=p/64$ and
$Q=q/64$ in the two-order average in the paper. No other charges,
kernel constraints or pair discounts are used.

## Arithmetic

The [standard library reader](table.py) checks positivity using
successive Schur complements and builds the projected polynomials by
explicit Gegenbauer expansion. The [second reader](second.py) uses
all leading principal minors, a backward recurrence on trivariate
polynomials and a separate change of basis. Its dependencies are NumPy
and python-flint. They compare the integers before subdivision.

Order the three products and split the range at $1/2$. This gives
four sectors according to the number of coordinates in the upper
interval. The polynomial apart from charges has a tensor part and
three univariate parts. All are in the Bernstein basis on the sector
and rounded up in units of $2^{-42}$. On the lowest sector the
degrees are 36 in each variable and 72 on the edges. Elsewhere
the degrees 39 and 78 suffice since the last two features have
degree two, and the squared diagonal includes the linear factor
$1-\beta$. The price terms are bounded separately on each box by
the [integer checker](third.cpp). This adapts the
[contact checker](../../../angular/record/verification.md) to
the four sectors and the new coefficients.
## Two subdivisions

For the second verification run `bash audit.sh fifth 6`. The final
argument in either script is the maximum worker count. Both scripts
can run with one worker. The second reconstructs the integer inputs
using [second.py](second.py) and adapts
[Kravatskiy's MIT-licensed code](../../../angular/record/kr/LICENSE)
in a temporary directory using [upstream.py](upstream.py). It uses
the [same charge formulas](../../../angular/record/tilt.hpp) as the
6999 contact proof. These are internal checks with shared mathematics.

Here are the changes to the earlier [verification argument](../../../angular/record/verification.md).

* The integer angular unit $U$ is the largest power of two times
  the reduced denominator of $c=1-2/(4+h)$ that is at most $2^{29}$.
  Each step uses the actual endpoints in units of $1/U$.
* On every wide axis $[-1,1/2]$, the first algorithm starts with
  three equal intervals, using a de Casteljau split at $-1/2$ and
  bisecting the larger child. The second starts with a single
  de Casteljau split at $0$. Both then bisect. In both, the first two
  rounds skip the narrow axis $[1/2,c]$. Every operation rounds
  **up**. The first schedule helps line up the hat breakpoints.
  The second retains the original tensor degree throughout.
* Write $s=pu+qv$ in numerator units for one order. With $t,u,v$
  also in numerator units, the price before multiplying by its
  hat and price coefficient, including the factor $1/2$ for the
  order, is bounded above by
  $$
    \frac{L-(N-2)(2as-a^2-L)}{8192U^2},\qquad
    L=\frac{(p^2+q^2)U^2}{2}+pqtU,
  $$
  for any $a\ge0$, or by $L/(8192U^2)$ using a zero lower bound
  on the hinge. In the first algorithm round the selected numerator
  upwards after division by $U^2/2^{21}$, then multiply by the hat
  numerator and integer price and round upwards after division by
  $2^{34}U$. The second divides first by $8192U$, then after
  multiplication by $U^2$. Both have combined denominator $8192U^3$.
  Each uses a single convex combination on a box when mixing two
  upper bounds.
* All three first runs used undefined behavior checks. Their logs
  record 996,760 boxes in total. The second traversal visited
  1,549,695 boxes. The strict offset is included in both tests.
[Optional optimizer reconstruction and repair of missed peaks](search/README.md).
