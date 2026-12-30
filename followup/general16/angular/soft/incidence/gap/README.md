# One gap on all chords, with a condition in common neighborhoods

Let $X$ be the contacts of a center in a packing of unit balls in
dimension sixteen. Suppose that any two members of $X$ touch or
have squared distance at least six. There is **no other restriction
on a pair** unless they both touch another member of $X$.

**Theorem.** If the squared distance between any two members of
$X$ that touch a common third member of $X$ lies in $\{4,6,8,12\}$,
then $|X|\le4320$.

Equivalently, on the sphere of radius two the only extra test is on
the chords in each common neighborhood of two touching centers, one
being the original center. The Barnes–Wall contact star attains the
bound. For example its chords all have even squared lengths, and
the common neighborhood of two touching sites is closed under
reflection in their midpoint. On the common sphere of radius
$\sqrt3$ this excludes squared chord 10, whose reflection at one end
would give squared chord 2. Antipodality is not needed in the proof.
The theorem does not classify equality.

## Proof

Assume 4321 contacts exist and take exactly $n=4321$ of them. All
hypotheses persist. Translate the center to the origin and use the
[notation of the star estimate](../star/README.md) with
$x=a\cdot b$, $y=b\cdot c$, $z=c\cdot a$. The possible products
are in $[-4,1]\cup\{2\}$. In case $y=z=2$ we have
$x\in\{-2,0,1,2\}$.

Let $I=(-4,-2,-1,0,1,2)$, $h=(1,280,1024,1710,1024,280)$.
Let $g$ be the vector of the six indicators of these knots with
linear interpolation on each of the four intervals covering $[-4,1]$.
For $U_0(t)$ start with $g-h/4319$, omit the entry for knot zero
and append $1/30$. For the columns $U_1,\ldots,U_5$ start with $g$.
Append to every column two entries for each of the four intervals
in order. Off the interval the entries are zero. On it let $v$ be
the affine increasing coordinate from 0 to 1 and use the entries
$4v(1-v),4v(1-v)(2v-1)$. At either endpoint these vanish.

The 637 entries of [base.json](base.json) give seven positive
coefficients $b_1,\ldots,b_7$, followed by the upper triangles in
row order of six symmetric positive definite matrices $F_0,\ldots,F_5$
of size fourteen. With $P_j^d$ the normalized zonal polynomial
for the unit sphere in $\mathbb R^d$, put

$$
\begin{aligned}
 P(x)&=\sum_{j=1}^7 b_j P_j^{16}(x/4),\\
 Q&=(1-y^2/16)(1-z^2/16),\\
 K(x;y,z)&=\sum_{j=0}^5 (1+3j^2)
 Q^{j/2}P_j^{15}\left(\frac{4x-yz}{16\sqrt Q}\right)
 U_j(y)^t F_j U_j(z),\\
 D(y)&=K(4;y,y),\\
 S(x,y,z)&=\tfrac13\sum_{\rm cyc}\left[K(x;y,z)+
 \frac{D(y)}{4319}+P(x)+\frac{P(4)}{4320}\right].
\end{aligned}
$$

The projected kernel uses polynomial continuation at $Q=0$.
The rational checks give $S<0$ on every feasible distinct triple.
The total of $S$ over all ordered distinct triples is nonnegative.
Indeed the $K$ term for each fixed pole sums with the diagonal to a
nonnegative number by the addition theorem on its orthogonal complement
and the Schur product theorem. Each omitted diagonal is restored by
the $4319=n-2$ occurrences of the diagonal correction. The $P$
terms sum to $n-2$ times the ordinary zonal sum with its diagonal,
since each site has $4320=n-1$ partners. This contradiction proves
the theorem.

## Rational checks

The Gram test is $G=32-2(x^2+y^2+z^2)+xyz\ge0$. Use 20 charts
from triples of the four intervals, 10 from pairs of intervals and
one fixed two, then four for the possible third arguments when
two products equal two. Symmetry covers all orders. The degree
of $S$ is at most 16 since a pair of cubic columns adds six to
the maximum projected degree ten. On the diagonal this gives the
same bound in one variable.

[expand.py](expand.py) uses python-flint and NumPy, leading minors,
the zonal recurrence, and direct expansion in each affine chart.
The Bernstein check accepts only strict negativity of $S$ or
strict negativity of $G$. It uses 1367 sign leaves and 15 exclusions.
[plain.py](plain.py) uses only standard Python, positive Schur pivots
and explicit scalar formulas. It interpolates on uniform grids of
degrees 16 and 4 for $S,G$, reverses the order of bisection and
rounds the rescaled ordinates and all bisections upward to integers.
It accepts 1382 leaves. Both reach depth 33.
The checks are internal.

The SHA-256 of the data file is
`8f8be1d8eedb2a5d4d966d762609776cf65f0dd30f7e35ee69d612f57e1ab631`.

~~~sh
set -eo pipefail
python -IB expand.py base.json | diff -u base.log -
python -ISB plain.py base.json | diff -u plain.log -
~~~
