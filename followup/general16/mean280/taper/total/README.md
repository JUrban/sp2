# Weighted kissing bounds in sixteen dimensions

[Six-page mathematical reduction](../direction.pdf) · [Sharp projection theorem](../rank.md) · [Three-angle criterion](../directions.md)

At any center of any 16-dimensional unit ball packing, sum
$(1-x/h)_+$ over the other centers at squared distances $4+x$.
The table gives strict upper bounds $N$ for this sum.

| $h$ | $N$ | Data | First verification |
|---:|---:|:---|:---|
| $1/8$ | 7040 | [Input](eighth/certificate.json.xz) | [Passed](eighth/check.log) |
| $3/20$ | 7045 | [Input](twentieths/certificate.json.xz) | [Passed](twentieths/check.log) |
| $1/5$ | 7070 | [Input](fifth/certificate.json.xz) | [Passed](fifth/check.log) |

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
