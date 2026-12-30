# A sharp bound on contact stars using the chords in each common neighborhood

**[Counting contacts through common neighborhoods](../chords.pdf)** · [Source](../chords.tex) · [Three prices](../star/README.md) · [Midpoint reflections](../gap/README.md)

This result concerns a single center in a packing of unit balls in
dimension sixteen. Let $X$ be its $n$ contacts, translated so the
center is zero. Assume that **all squared distances within $X$** belong to

$$ \{4\}\cup[6,10]\cup\{12\}\cup[14,16]. \tag{1} $$

No antipodality or lattice hypothesis is used.

**Simple form.** If the squared distance between any two members of
$X$ touching a common third member of $X$ is in
$\{4,6\}\cup[8,28/3]\cup\{12\}$, then $n\le4320$.
This tests just pairs inside the common neighborhood of two touching
centers. At equality $X$ is antipodal, has only even squared distances
and after scaling is a spherical 7-design. Barnes–Wall attains equality.

**Quantitative form.** For $a,b\in X$ distinct let
$x=x_{ab}=a\cdot b=4-|a-b|^2/2$. Let $m_{ab}$ count the members $c$
of $X$ with $a\cdot c=b\cdot c=2$. Define

$$
\begin{aligned}
 w(x)&=
 \begin{cases}
  x+4&-4\le x\le-3,\\
  x^2(1-|x|)&|x|\le1,\\
  0&x=\pm2 ,
 \end{cases}\\
 \Phi(x)&=
 \begin{cases}
    x(1-x)& 0\le x\le1,\\
    u(u-2/3)(3+5u)/8& x=-u,\quad 0\le u\le1,\\
    0 &\text{otherwise}.
 \end{cases}
\end{aligned}
$$

For $n\ge4320$ one has, with **ordered** distinct pairs on both sides,

$$
 5120(n-4320)(n/4320)^2+\frac{n-2}{12000}\sum w(x_{ab})
 \ \le\ \sum m_{ab}\Phi(x_{ab}). \tag{2}
$$

Thus $\sum m_{ab}\Phi(x_{ab})\le (7/20)\sum w(x_{ab})$ suffices for
the sharp bound and its equality statement. At $n=4320$ the coefficient
$4318/12000$ exceeds $7/20$. Each excess contact would need more than
15360 ordered triples with a positively charged chord, since $\Phi\le1/3$.
The simple form follows because all contributing chord terms there
are nonpositive. Triangles with a common contact must have squared
base at most 12 by the cosine bound (project the base endpoints
orthogonally to the common contact).

**Packing implication.** In an arbitrary packing assume that all squared
separations lie in $\{4\}\cup[6,10]\cup[12,14]\cup[16,18]\cup\cdots$.
In a contact star the interval $[12,14]$ still permits $(12,14)$.
To use (1), exclude $(12,14)$ within any star with more than 4320
contacts and also apply the indicated common-neighbor test there.
Then the center density is at most $1/16$, by the
[reversed kernel](../../../../defect/interpolate/full/even/quad/reverse/reverse.pdf)
at the switch $S=8$. More generally one can pay positive charges with
a deficit at other sites or a negative sum at noncontact distances.
There is no unconditional control of those charges here.
## The three-point proof

Use $x=a\cdot b$, $y=b\cdot c$, $z=c\cdot a$ and $P_j^d$ the
normalized zonal polynomial of the unit sphere in $\mathbb R^d$.
Fixing $c$ as pole gives a positive semidefinite kernel on the other
vectors by the addition theorem in dimension 15.

$$
 Q=(1-y^2/16)(1-z^2/16),\qquad
 Z_j(x;y,z)=Q^{j/2}P_j^{15}\left((4x-yz)/(16\sqrt Q)\right).
$$

This is the kernel on the normalized orthogonal projections multiplied
by their lengths (for unit vectors) to the power $j$. When either
projection vanishes use polynomial continuation. Then the positive
degrees give zero and degree zero gives one.

Here are all basis choices. For $t$ in the permitted set of products
use a six-vector $g$ indexed by $I=(-4,-2,-1,0,1,2)$. It is the
corresponding unit vector at each of these six numbers, linearly
interpolated on $[-1,0]$ and $[0,1]$, and constant at the $-4$ value
on $[-4,-3]$. Put $h=(1,280,1024,1710,1024,280)$. Start the column
$U_j(t)$ with the following rows.

* For $j=0$ use $g-h/4319$, dropping the entry with index zero.
* For $1\le j\le3$ use $g$, dropping the entry with index $-4$.
* For $j=4$ and $5$ use the moments $\sum_{i\in I}(i/2)^k g_i$ for
  $k\in(0,1,2,3)$ and $k\in(0,1,2,4)$ respectively.

Append seven entries to every column. Let $A=t+4$ on $[-4,-3]$,
$B=t(1+t)$ on $[-1,0]$, $C=t(1-t)$ on $[0,1]$, each zero off its
given interval. The entries are

$$ A,\ A(2A-1),\ A(2(2A-1)^2-1),\ B,\ Bt,\ C,\ C(2t-1). $$

[star.json](star.json) contains 447 rational numbers. The first three
are positive coefficients $b_2,b_4,b_6$. The rest are the upper
triangles, in row order, of symmetric positive definite matrices
$F_j$, $0\le j\le5$, of orders $12,12,12,12,11,11$. Define

$$
\begin{aligned}
 P(x)&=\sum_{j=2,4,6} b_j P_j^{16}(x/4),\\
 K(x;y,z)&=\sum_{j=0}^5(1+3j^2)Z_j(x;y,z)U_j(y)^tF_j U_j(z),\\
 D(y)&=K(4;y,y),\\
 S(x,y,z)&=\tfrac13\sum_{\rm cyc}\left(
   K(x;y,z)+D(y)/4318+P(x)+P(4)/4319\right).
\end{aligned}
$$

The main exact sign test on three distinct indices is

$$ S+\frac{\sum_{\rm cyc} w(x)}{1500000}
    \le \frac{1}{125}\sum_{\rm cyc}1_{y=z=2}\Phi(x). \tag{3} $$

The second test is a polynomial lower bound for the diagonal.

$$
 D(t)>\frac{273}{10000}+
    \sum_{j=1}^6 \alpha_j\left(P_j^{16}(t/4)+1/4319\right), \tag{4}
$$
where $10^6\alpha=(106181,691713,1024821,2034854,2612923,934754)$.

Sum (3) over ordered distinct triples. For each pole, including the
diagonal of $K$ would give a nonnegative sum by the Schur product
theorem. The actual diagonal terms are multiplied by $(n-2)/4318$.
The analogous two-point diagonal factor is $(n-1)/4319$ and the
two-point sum has multiplicity $n-2$. Therefore

$$
 \sum_{a,b,c\ {\rm distinct}}S
 \ge (n-4320)\left(
 \frac{\sum_{a\ne b}D(x_{ab})}{4318}
 +\frac{n(n-2)P(4)}{4319}\right). \tag{5}
$$

At $n\ge4320$, each sum of $P_j^{16}(t/4)+1/4319$ over ordered
distinct pairs is nonnegative, by adding the diagonal. Thus the
first numerator in (5) exceeds $273 n(n-1)/10000$.
The exact rational check gives

$$
 \frac{125\cdot4320}{3}
 \left(\frac{4319\cdot273}{4318\cdot10000}+
 \frac{4318}{4319}P(4)\right)>5120.
$$

The parenthesis in (5) divided by $n^2$ has a lower bound obtained
by (4) that increases with $n$. Multiplying (5) by $125/3$ and
using (3) proves (2). In the sum of (3) each ordered pair occurs
three times for each choice of a third index, and the indicated
third indices on the right count exactly $m_{ab}$.

If $n=4320$ under the sufficient test, every $w$ vanishes and (5)
is an equality. Hence all products are in $I$. At each pole the
sum of the $U_0$ columns is zero by positive definiteness of $F_0$.
This forces the six multiplicities $h$, including exactly one
antipode. The three ordinary zonal sums vanish separately, so the
moments in degrees 2, 4 and 6 agree with those of the sphere. The odd
ones agree by antipodality. This proves the claimed rigidity.
## How to verify

Use Python 3.10+ and enable assertions. The first path needs
python-flint and NumPy and the second only the standard library.
The shared scalar input [star.json](star.json) has SHA-256
`47e0ec4df136a662560094770cdb202b528a7eedd39f4581114b5ce12c1be567`.

~~~sh
set -eo pipefail
python -IB certify.py star.json | diff -u certify.log -
python -B diagonal.py star.json | diff -u diagonal.log -
python -ISB values.py star.json | diff -u values.log -
~~~

The cyclic expression is symmetric. In a triple take first the
arguments in $\{-2,2\}$ or in $[-4,-3]$, sorted by label. The long
arguments are independently $-4+r$ with parameters between zero and one.
The remaining arguments are in $[-1,1]$. Order the latter by
decreasing magnitude and test every sequence of signs. Use magnitudes
$t,tu,tuv$ as many as needed with parameters in $[0,1]$. This
covers all possibilities in 42 charts including the endpoints.
The factor $1_{y=z=2}$ can charge a nonzero term only on the two
charts with two fixed twos and one inner argument.

Let $F$ be the left minus right side of (3) and
$G=32-2(x^2+y^2+z^2)+xyz$. A Gram determinant gives $G\ge0$.
Before the substitutions $F$ has total degree at most 16 since the
columns have degree at most three and $Z_j$ degree at most $2j$.
The same is true of $D$ with one argument. Each substitution is
multiaffine, so $F$ has degree at most 16 in each parameter and
$G$ at most three. The two sign tests use successive bisection,
stopping only when all tensor Bernstein ordinates of $F$ are
nonpositive or all those of $G$ are strictly negative.

* [certify.py](certify.py) expands by the Gegenbauer recurrence
  and converts from the monomial basis. Positive definiteness uses
  leading minors. The cover has 2245 sign leaves and 1818 outside
  the Gram region. [diagonal.py](diagonal.py) checks (4).
* [values.py](values.py) checks positive Schur pivots, uses
  explicit formulas evaluated on the regular grids of degree 16 and
  4 for $F,G$ respectively and converts by exact interpolation. All
  matrix and interpolation scales are positive. After interpolation
  an integer rescaling with upward rounding and then upper rounding
  at every bisection preserve sufficient upper bounds. The variables
  are visited in the reverse order. There are 4846 leaves. The same
  script verifies (4) and the coefficient comparison independently.

Both covers reached maximum depth 28. The checks are internal.
The [line theorem](../README.md) has different hypotheses and counts
common adjacent lines with either sign of the triangular product.
## Allowing all the chords at the switch $S=8$

Here is a second certificate. In (1) use instead

$$ \{4\}\cup[6,10]\cup[12,14]\cup\{16\}.\tag{6} $$

In $w$ replace the long piece by $-2-x$ on $[-3,-2]$ and use zero
also at $-4$. Call the result $w_8$. Keep $\Phi$ as before. Then

$$
 4800(n-4320)(n/4320)^2+\frac{n-2}{14000}\sum w_8(x_{ab})
 \ \le\ \sum m_{ab}\Phi(x_{ab}) \qquad(n\ge4320).\tag{7}
$$

In particular $\sum m\Phi\le(3/10)\sum w_8$ suffices for the
sharp bound and the same rigidity. Each excess contact would need
more than 14400 ordered triples with a positively charged chord.

To prove this use [switch.json](switch.json), SHA-256
`8bc0b69f4a40db2fb7b30e98039ce490a954636d2bbf5826ce737bc2b220868a`,
with the same matrix orders. Use $g(-2)$ throughout $[-3,-2]$
and $A=-2-t$ on this interval instead of the long piece in the
first certificate. In (3) set the coefficient of $\sum w_8$ to
$1/100000$ and the coefficient on the right to $7/50$.
In (4) use the constant $468/1000$ with
$10^6\alpha=(1899611,9383494,18430716,18483104,40308538,0)$.
The multiplier $50/21$ on (5) now gives the claimed 4800 with room
to spare. Since $4318/14000>3/10$, the same argument applies at equality.

To cover the domain, first work without $-4$. Replace $-4+r$ by
$-2-r$ in the earlier charts. Four charts need no subdivision.
If all three products are at most $-2$, the squared length of
the sum of the three vectors forces all products to be $-2$.
The same reasoning after negating one vector applies when two
products are $2$ and the third is at most $-2$. Thus the three
charts with one or more long arguments and the rest fixed at
$-2$, and the chart with two fixed twos and one long argument,
reduce to the included fixed endpoints.
If one product is $-4$ the other two are opposite. Add exactly
the two charts $(-4,t,-t)$ for $0\le t\le1$ and $(-4,2,-2)$.
This leaves 40 charts. At depth at most 13, the polynomial check
uses 138 sign leaves and 9 outside leaves and the interpolation
check uses 159 leaves.

~~~sh
python -IB certify.py switch.json switch | diff -u switch.log -
python -B diagonal.py switch.json switch | diff -u slope.log -
python -ISB values.py switch.json switch | diff -u second.log -
~~~

For the global squared-distance restriction in the packing implication,
(6) holds in every contact star. Thus for a sharp packing bound
it suffices to check $\sum m\Phi\le(3/10)\sum w_8$ only at sites
with more than 4320 contacts. There is also an averaged version.
Put $T_p=\sum m\Phi-(n_p-2)\sum w_8/14000$ for those sites
and $T_p=0$ at the others. In a periodic packing with $N$ sites per
period and center density $\rho$, the reversed kernel gives

$$
 H(8)(16\rho-1)N\le
 \sum_{p}\left[\frac{\max(T_p,0)}{4800}
 -(4320-n_p)_+ +\sum_{q:\ |q-p|>2}G_{H(8)}(p-q)\right].
$$

Here $p$ runs over representatives and $q$ over all centers.
The last sum is nonpositive under the stated global restriction.
The same comparison holds up to a boundary error in a large ball,
by the decay of the kernel and bounded point counts per unit volume.
## A single open interval in the common neighborhood

The following variant uses no count at squared chord 10. Under (6)
write $\Psi(x)=x(1-x)$ when $0<x<1$ and zero otherwise. Then

$$
 2380(n-4320)(n/4320)^2+\frac{3(n-2)}{25000}\sum w_8(x_{ab})
 \ \le\ \sum m_{ab}\Psi(x_{ab}) \qquad(n\ge4320).\tag{8}
$$

In particular, it suffices that $\sum m\Psi\le\frac12\sum w_8$.
For the simple form, take **no chord of squared length in $(6,8)$
in the common contact set of a touching pair** involving the center.
Each excess contact would require more than 9520 ordered triples in
this interval. At equality the rigidity from (2) still holds under
the indicated sufficient test. The packing implication and averaged
comparison after (7) hold with these changes as well.

Use [positive.json](positive.json), SHA-256
`788ff8f755333ac034424739ae33475d55c60727079acebb5b4ad5fab4342089`,
with 693 rationals. Keep the basic entries for (7).
With $T_i$ the Chebyshev polynomials of the first kind, replace
the seven appended entries by the following ten in the order shown.

$$
 (A T_i(2A-1))_{i=0}^3,\quad
 (B T_i(t))_{i=0}^2,\quad
 (C T_i(2t-1))_{i=0}^2 .
$$

The block orders become $15,15,15,15,14,14$. For (3)
use $10^{-7}\sum w_8$ and $\frac1{1200}\sum 1_{y=z=2}\Psi(x)$.
For (4) use the constant $138/100000$ and
$10^6\alpha=(7829,44839,95555,230487,232838,334970)$.
Multiply (5) by 400. This gives (8) since
$4319\cdot138\cdot400\cdot4320/(4318\cdot100000)>2380$.
The columns now have degree at most four, so use degree 18
for the polynomial and diagonal in the same 40 charts.
The sign and exclusion counts are 607 and 227. The interpolation
proof takes 878 leaves. Both reach depth 23.

~~~sh
python -IB certify.py positive.json positive | diff -u positive.log -
python -B diagonal.py positive.json positive | diff -u gain.log -
python -ISB values.py positive.json positive | diff -u direct.log -
~~~

The radial function at this switch has a double zero at eight.
The charge in (8) can approach this endpoint linearly. This
prevents an immediate pointwise comparison with a constant multiple
of the radial loss, even with a uniform bound on multiplicities.
