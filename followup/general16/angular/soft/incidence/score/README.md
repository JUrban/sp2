# A weighted test at 280 common neighbors

[Ten-page paper](score.pdf) · [LaTeX](score.tex)
All squared distances in this note are between distinct sites of
a packing of unit balls in dimension sixteen. Set
$x=(d-4)/2$, $\ell=(1-x)_+$,
$p(d)=\ell^4$ and $q(d)=(\ell+\ell^3)/2$ for squared distance $d$.
Use ordered sums. For centers $a,b$, put

$$
 Q_{ab}=\sum_{i\ne a,b}q(d_{ai})q(d_{bi}),\qquad
 m_j(a,b)=\sum_{i\ne a,b}(\ell_{ai}\ell_{bi})^j .
$$

**[Balancing 72 shared contacts](link/motion.pdf)** · [Tests and verification](link/README.md). A smaller weight gives the 280 test for independent motions of Barnes–Wall and two families including nonlattice examples. Theorem 4 combines local fits with deficient stars. The density criterion needs an additional rule on longer distances.

**[Compression of the second shell](strain/compression.pdf)** · [Tests](strain/README.md). The 280 condition holds under explicit small affine strains of complete even examples. A second version works with different choices at each site and gives credit for missing neighbors.

## Two sharp tests

Suppose the weighted average of $Q_{ab}$ over pairs with weights
$p(d_{ab})$ is at most 280. Equivalently, the sum of
$p(d_{ab})(Q_{ab}-280)$ is nonpositive. This convention covers zero total
weight. In a periodic packing count the first site per period and include
all images of the others. In general sum with the first site in a ball
of radius $r$ and allow an upper error $o(r^{16})$ along balls realizing
the upper density.

Under this test, **either** of the following squared-distance rules
gives center density at most $1/16$.

* All distances in $[4,10]\cup[12,14]\cup[16,18]\cup\cdots$.
* All distances in $[4,8]\cup[10,14]\cup[16,18]\cup\cdots$.

Barnes–Wall passes both with equality. No gap after contact is needed.
There is no general proof of the average at 280. At a touching pair
the available [unconditional bound](../../wedge/joint/contacts.md)
is 533 even just for exact shared contacts.

## Underlying inequalities without any distance restriction

Set $X=4-d/2$, and use one of the following prices.

$$
 L_8(d)=\frac{(X+4)^2(X+2)X^2(X^2-1)}{576000},\qquad
 L_{12}(d)=\frac{(X+4)^2(X+2)^2 X(X^2-1)}{1105920}.
$$

For rule $s=8,12$ in the order above put
$\alpha=L_s(4)=3/1000,1/320$ respectively and
$\beta=3/100,1/50$ respectively.
Let $D(d)=128(6-d)(8-d)/d^5+\beta x(1-x)$ on $[4,6]$
and zero above six. For $d=d_{ab}$ define
$J_{ab}=0$ below six, $J_{ab}=L_s(d)m_6(a,b)$ otherwise,
using $m_3$ instead if $s=12$ and $8<d<10$.

**Theorem.** In any finite packing of $N$ unit balls,

$$
 \sum D(d)\le4320N+
 \sum \left\{\alpha p(d)(Q_{ab}-280)+J_{ab}\right\}.\tag{1}
$$

The inequality holds per period and with the usual surface error for
a ball window. The only possible positive charge in $J$ is at squared
distance in $(10,12)$ for $s=8$, in $(8,10)$ for $s=12$.
On the corresponding distance set the [modular kernel](../../../../defect/interpolate/full/even/quad/reverse/reverse.pdf)
at $c=H(s)$ is nonpositive beyond six, and at most $D$ from four to
six by the [first-annulus comparison](../../full/soft.pdf). Fourier
positivity thus gives the sharp density tests. Both the interval
condition and the averaged hypothesis can be relaxed by using the
actual signed terms in (1) and the radial sum.

### Elementary contact case

Let $n>0$ be the number of contacts at a center. Let $k$ be the average
number of common contacts of this center and one of its contacts.
If the squared chords avoid $(4,6)$ and $(10,12)$, then

$$ n-4320\le \frac{324}{25}(k-280). $$

The second version uses $(4,6)$ and $(8,10)$ and the coefficient $27/2$.
Indeed $L_s$ has positive coefficients in normalized zonal polynomials
of the angular product $1-d/8$ through degree seven, constant term
$1/4320$, and $L_s(0)=1-280\alpha$. On adding the diagonal and using
the remaining nonpositive signs one gets
$n^2/4320\le n(1-280\alpha)+\alpha nk$. At $n=4320$, $k\le280$,
the star is a spherical 7-design and all squared chords are even.
## Verification of (1)

Use the notation of the [signed proof](../../signed/README.md)
for $T_k,v,g,A,h,F$ and replace $R$ by $L_s$ at contact.
The matrices in [blocks.txt](blocks.txt) or [other.txt](other.txt)
are in units of $b_k/10^{11}$ with $b_k$ the eight coefficients of
$L_s$ from the elementary argument. They are positive definite,
with top-left entries $b_k$. The exact checks give three inequalities.

1. $A(x)(2h(x)-A(x)F(x,x,0))\ge D(d)+280\alpha p(d)$.
2. On $6\le d\le16+4x+4y$,
   $A(x)A(y)F(x,y,d)\le ((1-x)(1-y))^jL_s(d)$
   for the power $j$ in $J$.
3. For $d_x=4+2x$ and $0\le x,y,z\le1$,
   $\sum_{\rm cyc}A(x)A(y)F(x,y,d_z)
    \le\alpha\sum_{\rm cyc}q(d_x)q(d_y)p(d_z)$.

Use $0\le x,y\le1$ in the first two as well. At each center sum the
kernel $A(x)A(y)F$ over its ordered neighbor pairs through six,
including the diagonal. The addition formula and projection in the
zeroth block give a lower bound $U^2/4320$, where $U=\sum A(x)h(x)$.
Use $U^2/4320=2U-4320+(U-4320)^2/4320$ and the first test.
For the off-diagonal terms group triangles of three short sides using
the third test. Each remaining triangle contributes at most one pair
of opposite orientations by the second test. This gives (1) with
room for the squares and the pointwise and cyclic surpluses.

[direct.py](direct.py) uses monomial arithmetic with python-flint and
NumPy, [interpolate.py](interpolate.py) scalar interpolation with the
Python standard library. The degree bounds after clearing denominators
are the same as in the signed proof. We use 16 for the diagonal, 16 per
variable for the cyclic condition (actual maximum 12), and $(11,11,7)$
for the chord conditions except that the last needs $(16,16,7)$.
Both scripts test the exact signs by tensor Bernstein subdivision.
The SHA-256 digests of the two integer tables, in order, are

~~~text
9249c309e3c2ee3ba1c6481bb1c58920ba03b01f9cdd19464a7817c810e79ad6
4bc51d02600f40367751c65a7b7b242d7b4340bd67ac521942b09186961efc83
~~~

~~~sh
set -eo pipefail
python -IB direct.py | diff -u direct.log -
python -ISB interpolate.py | diff -u interpolate.log -
python -IB direct.py other | diff -u other.log -
python -ISB interpolate.py other | diff -u second.log -
python -ISB rates.py | diff -u rates.log -
python -ISB shares.py | diff -u shares.log -
python -ISB shares.py other | diff -u other-shares.log -
~~~

The last three commands check the constants in the first-order
calculations. On squared dilation by a factor $1+\eta$ the two upper
expressions after radial transfer at $C=24576/5$ have derivatives
$-8C$ times $1949/2048$ and $32687/32768$ respectively. A bounded
correction computed from the observed triangles restores the exact
first variation at either end of each short edge in an even reference.
The argument uses the geometric estimates of the
[signed-chord paper](../../slopes/slopes.pdf) for nearby placements.
