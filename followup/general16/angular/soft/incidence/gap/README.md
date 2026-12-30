# One gap on all chords, with a condition in common neighborhoods

**[Counting contacts through common neighborhoods](../chords.pdf)** · [Source](../chords.tex) · [Three prices](../star/README.md) · [Midpoint reflections](../gap/README.md)

Let $X$ be the contacts of a center in a packing of unit balls in
dimension sixteen. Suppose that any two members of $X$ touch or
have squared distance at least six. There is **no other restriction
on a pair** unless they both touch another member of $X$.

**Theorem.** If the squared distance between any two members of
$X$ that touch a common third member of $X$ lies in $\{4\}\cup[6,8]\cup\{12\}$,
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

**Equivalent geometric form.** For each $c\in X$, take the set $Y_c$
of contacts common to $0$ and $c$. Form its union with its reflection
about $c/2$, identifying any coincidences. Require only that the
resulting set has minimum distance two or more, separately for each
$c$. No reflected point has to be present in the original packing.
Indeed $Y_c$ lies on the sphere of radius $\sqrt3$ about $c/2$.
Reflecting just one endpoint changes the squared chord $d$ to $12-d$.
The only obstruction to the completion is $8<d<12$.
There is no restriction on how two different completed sets interact.

**Packing consequence.** Suppose all squared distances belong to
$\{4\}\cup[6,10]\cup[12,14]\cup[16,18]\cup\cdots$. If this completion
works for every touching pair, the center density is at most $1/16$.
It is enough to check edges incident to a site with more than 4320
contacts. Use the [reversed kernel](../../../../defect/interpolate/full/even/quad/reverse/reverse.pdf)
at the switch eight, which is nonpositive on all these noncontact
distances. The [other star inequalities](../star/README.md) give
different conditions. In particular one forbids only $(6,8)$ inside
the common neighborhoods for exactly the same density question.

## Proof

Assume 4321 contacts exist and take exactly $n=4321$ of them. All
hypotheses persist. Translate the center to the origin and use the
[notation of the star estimate](../star/README.md) with
$x=a\cdot b$, $y=b\cdot c$, $z=c\cdot a$. The possible products
are in $[-4,1]\cup\{2\}$. In case $y=z=2$ we have
$x\in\{-2,2\}\cup[0,1]$.

Let $I=(-4,-2,-1,0,1,2)$, $h=(1,280,1024,1710,1024,280)$.
Let $g$ be the vector of the six indicators of these knots with
linear interpolation on each of the four intervals covering $[-4,1]$.
For $U_0(t)$ start with $g-h/4319$, omit the entry for knot zero
and append $1/30$. For the columns $U_1,\ldots,U_6$ start with $g$.
Append to every column two entries for each of the four intervals
in order. Off the interval the entries are zero. On it let $v$ be
the affine increasing coordinate from 0 to 1 and use the entries
$4v(1-v),4v(1-v)(2v-1)$. At either endpoint these vanish.

The 742 entries of [interval.json](interval.json) give seven positive
coefficients $b_1,\ldots,b_7$, followed by the upper triangles in
row order of seven symmetric positive definite matrices $F_0,\ldots,F_6$
of size fourteen. With $P_j^d$ the normalized zonal polynomial
for the unit sphere in $\mathbb R^d$, put

$$
\begin{aligned}
 P(x)&=\sum_{j=1}^7 b_j P_j^{16}(x/4),\\
 Q&=(1-y^2/16)(1-z^2/16),\\
 K(x;y,z)&=\sum_{j=0}^6 (1+3j^2)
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
one fixed two, then three for the possible third arguments when
two products equal two. Symmetry covers all orders. The degree in each
variable of $S$ is at most 18 since a pair of cubic columns adds six to
the maximum projected degree twelve. On the diagonal this gives the
same bound in one variable.

On a box write $S,G$ in the same tensor Bernstein basis, up to
independent positive scalings. Let $p_i,g_i$ be the resulting
coefficients or upper bounds on them. If all $g_i$ are negative,
the box is impossible. Otherwise it suffices to find $\mu\ge0$
with all $p_i+\mu g_i<0$. These inequalities give lower and upper
bounds on one number. With $g_i=0$ we test $p_i<0$ directly.
The Bernstein weights are nonnegative and sum to one, so at any
point with $G\ge0$ this proves $S<0$. A failed test only asks for
subdivision.

[expand.py](expand.py) uses python-flint and NumPy, leading minors,
the zonal recurrence and direct expansion in each affine chart.
It tests the lower endpoint of the allowed multiplier range against
the strict upper constraints. There are 1639 sign leaves and 9 boxes
excluded by the Gram test. [plain.py](plain.py) uses only standard
Python, positive Schur pivots and explicit scalar formulas. It
interpolates on uniform grids of degree 18, works from the upper
endpoint of the multiplier range, reverses the order of bisection and
rounds the rescaled ordinates and all bisections upward to integers.
It accepts 1648 leaves. Both reach depth 20. The checks are internal.

The SHA-256 of the data file is
`819feea8c71fb22fd61675ea1ecc0a92a36083cf52ce2e9945a52a6a9a7ae194`.

~~~sh
set -eo pipefail
python -IB expand.py interval.json interval | diff -u interval.log -
python -ISB plain.py interval.json interval | diff -u cross.log -
~~~

## Smaller separate proof

If the common chords are restricted to $\{4,6,8,12\}$,
[base.json](base.json) gives a separate certificate with 637
numbers, using terms only up through $j=5$ in $K$. Use the same
columns and formulas, dropping just the last matrix term. The degree
bound is 16. Here it suffices to check strict negativity of $S$ or
strict negativity of $G$ on every leaf without multipliers. Both
programs accept 1382 leaves on 34 charts with depth at most 33.

~~~sh
python -IB expand.py base.json | diff -u base.log -
python -ISB plain.py base.json | diff -u plain.log -
~~~
## How many failed reflections are necessary?

The result above has a quantitative version with its own data.
Only the gap after contact on general chords is assumed. Suppose
$n=|X|\ge4321$. Use $m_{ab}=\#\{c:a,b\in Y_c\}$ on ordered
distinct pairs in $X$, $x_{ab}=4-d_{ab}/2$ and $w(x)=
((x-i)(j-x)/(j-i))^2$ on the four intervals $[i,j]$ between
successive knots from $-4$ through $1$. Set $w(2)=0$.
Put

$$
 \Phi(-u)=\min\{9u/20,2u(2-u),2/3\}\ (0\le u\le2),\qquad
 \Phi(x)=-x(1-x)^2/1000\ (0\le x\le1)
$$

and use zero elsewhere. Then

$$
670(n-4320)(n/4320)^2+\frac{3(n-2)}{20000000}\sum w(x_{ab})
 \ \le\ \sum m_{ab}\Phi(x_{ab}).
$$

Consequently each excess contact forces more than **1005 ordered
triples** $a,b,c$ with $a,b\in Y_c$ and $8<d_{ab}<12$.
On the chord domain of the [switch at eight](../star/README.md)
it also forces more than 9520 other ordered triples with $6<d_{ab}<8$.

Use [cost.json](cost.json) in the seven-matrix formula above.
With $\delta=1/40000000$ the two exact checks verify

$$ S+\delta+6\delta\sum_{\rm cyc} w(x) <
       \sum_{\rm cyc}1_{y=z=2}\Phi(x). $$

The extra six charts test the three upper prices on each of
$[-2,-1]$ and $[-1,0]$ when $y=z=2$. They also verify

$$
 D(t)>3/4+\sum_{j=1}^6 b'_j(P_j^{16}(t/4)+1/4319),
$$

where $1000 b'=(5159,22505,57882,84466,99832,55029)$.
All zonal sums on the right, with the displayed shift, are
nonnegative on ordered distinct pairs by adding the diagonal.
As in the star proof, the sum of $S$ over distinct triples is
at least $(n-4321)\sum D(x_{ab})/4319$. After dividing the summed
upper comparison by three the constant terms therefore contribute
at least

$$
 (n-4321)\frac{n(n-1)}{4\cdot4319}+
 \frac{n(n-1)(n-2)}{120000000}.
$$

Each of the two coefficients of $n-4321$ and $1$, divided by
$(n/4320)^2$, is increasing and already exceeds 670 at 4321.
This proves the claim. Both verifiers give 948 leaves at
maximum depth 18. The digest of the data is
`5833ecda80320547812f965d357954164a76713af18a344a0092f71c24ab9de6`.

~~~sh
python -IB expand.py cost.json cost | diff -u cost.log -
python -ISB plain.py cost.json cost | diff -u exact.log -
~~~
