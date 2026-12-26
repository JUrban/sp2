# The exceptional $3+2$ case by rounding individual edges

Here is a second proof using integer parity in place of enumerating
multisets of cuts. It uses [the scalar conversion](../../a17/three/scalar.md)
and [the three-point bound](../../lead/line/triple.md).
The eleven common columns can be rounded to cuts with simultaneous
one-sided errors **below $7/9$ on every mixed edge** and **below one
on every within-group edge**, while preserving all four-vertex sum
inequalities. This forces the unique count vector directly.

## Budgets

Suppose five layers of span below $1/2$ have ten aligned internal
axes, and two frames in the three-space with a denominator-three
change of frame. Write $A$ for the three layers in the first
frame and $B$ for the remaining two. Use the notation of the
scalar conversion, including the slight stretching of the heights.
On each edge the three-space cost $b_e$ and the costs $q_e$ over
all eleven common columns must sum to at least eight, strictly
when the heights differ. Here $b_e$ on mixed edges is the squared
distance to the doubled grid sum and satisfies $b_e\le11/9$.
On a within-group edge it is the cost of the three remaining
columns weighted by $(t^2+t)/2$. The total of $b_e$ on the $A$
triangle is at most six, by the circle cut bound, and every
within-group edge has $b_e\le3$. Thus available loss on the
eleven common columns is
$$
 C=11\cdot6+6+3+6(11/9)-80=7/3.
$$
Write $L=6-\sum_e q_e$ for a column's loss. The sum of the eleven
losses is at most $C$.

We use two profiles $q_e=f(t_e)$ on common columns. Both are linear
between successive twentieths, equal to $t^2$ at the knots through
$1/2$, and have the following remaining knot values times $10^4$.

| Profile | Scaled values at $11/20$ through $20/20$ |
|---|---|
| 0 | 3035, 3650, 4325, 5050, 6050, 7400, 8300, 8950, 9500, 10000 |
| 1 | 3035, 3650, 4325, 5050, 5890, 7000, 8250, 8900, 9500, 10000 |

Profile 0 is the original scalar conversion. To justify profile 1
under a condition, put $w(t)=52t^2/(16+36t)$ and
$p(t)=2(1-w(t)-w(1-t))$. If in **some** common column
$$
 6-\sum_e w(t_e)\ge .67058824,
 \tag{1}
$$
use profile 1 throughout. Indeed $p(t)\le p(1/2)=8/17$ by
concavity and symmetry, and $.67058824-8/17>1/5$. Hence in
the preliminary budget of the scalar conversion, the sum of
loss allowances in (2) there can be reduced from $C$ to $C-1/5$
for every pair. This works also when the exceptional column is
the height column omitted from (2). The same proof now gives
the stated edge demands with profile 1, using [scalar.py](scalar.py)
for the rational inequalities. The final available loss for
profile 1 is still $C$.

## Rounding one column

A cut has indicators $d_e$ and is **balanced** if its parts have
sizes two and three. We allow all nontrivial cuts for now.
An edge error means $q_e-d_e$. For a balanced cut we additionally
require
$$
 \sum_{e\subset U}q_e\le\sum_{e\subset U}d_e
 \qquad(|U|=4).
 \tag{2}
$$
For such a cut let $E_A$ be the sum of errors on the three
edges in $A$. With either profile $L\ge0$ since $f(t)\le t$.

For profile 0, either (1) holds or there is a cut satisfying (2)
if balanced, with every edge error at most $.332L$ and
$E_A\le.85L$ if balanced. For profile 1 there is a cut satisfying
(2) if balanced and meeting **one row** of the following table.
The last column is required only for a balanced cut.

| Lower bound on $L$ | Within error | Mixed error | $E_A$ |
|---:|---:|---:|---:|
| 0 | $.17L$ | $.17L$ | $.85L$ |
| .705 | $.19L$ | $.19L$ | $.85L$ |
| .845 | $.332L$ | $.332L$ | $.85L$ |
| 1.49 | $.614$ | $.614$ | $1.4$ |
| 1.63 | $.871$ | $.656$ | $1.4$ |

The verification by integer inequalities is detailed below.

## Summing the rounding errors

If (1) is absent everywhere use profile 0. Otherwise use profile 1.
In either case choose a cut as above for each common column.

* With profile 0 or the first three rows throughout, the total error
  on any edge is at most $.332C<7/9$. If all cuts are balanced the
  $A$ triangle error is at most $.85C<2$.
* If row four occurs, remaining loss is at most $C-1.49<.845$.
  Thus all other rows used are among the first two. Each edge has
  total error at most $.614+.19(C-1.49)<7/9$. With all cuts balanced
  the triangle error is at most $1.4+3(.19)(C-1.49)<2$.
* If row five occurs, remaining loss is at most $C-1.63<.705$.
  Every other row used is the first row. Thus mixed edge errors
  total at most $.656+.17(C-1.63)<7/9$ each, and within-group errors
  total at most $.871+.17(C-1.63)<1$ each. The balanced triangle
  error is at most $1.4+3(.17)(C-1.63)<2$.

Let $N_e$ denote the integer count on an edge over all eleven cuts.
The mixed edges have common cost at least $8-11/9=6+7/9$, giving
$N_e\ge7$. Within edges have common cost at least five, giving
$N_e\ge5$. These minima are all odd and sum to 62. But odd counts
constitute a cut, by assigning each vertex the parity of its word
of eleven bits. There are at most six odd counts, so the total is
at least 66. Each of the eleven cuts separates at most six pairs,
hence all are balanced. Moreover exactly six counts are odd and
at their minima. The four others exceed their minima by one each.

The three edges on $A$ have common cost at least $24-6=18$ in total.
Their counts sum to more than 16 by the triangle error bound. This
sum is even by cut parity, hence all three counts equal six. Thus
the three members of $A$ are on the same side of the parity cut,
which has sizes three and two. Every mixed count is seven, and the
within-$B$ count is six.

## Applying the three-point bound

Each within-$A$ edge has common cost strictly below seven, so
$b_e>1$. Apply [the three-point inequality](../../lead/line/triple.md)
to $A$ and either one member of $B$. The six $b_e$ on those four
vertices sum to at most nine. By (2) the six common costs sum to
at most $3\cdot6+3\cdot7=39$. This leaves no room for any strict
edge demand. Both choices of the member of $B$ must therefore give
constant heights on these four vertices. All five heights then
coincide, giving zero common height-column cost, a loss of six
above the available $7/3$. This completes the contradiction.

## Integer checks

Run at repository root with GCC or an equivalent compiler supporting
signed 128-bit integer operations. See [the replay](round.log).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 15 g++ -std=c++17 -O3 -ftrapv -Wall -Wextra sprint/a53/three/round.cpp -o sprint/a53/three/round
taskset -c 15 sprint/a53/three/round
taskset -c 15 venv/bin/python -B sprint/a53/three/scalar.py
~~~

[round.cpp](round.cpp) orders the five phases around the circle.
Up to cyclic permutation there are just two orders of the $A,B$
labels, according as the two $B$ entries are consecutive or
nonconsecutive. Place the initial phase at zero. The remaining
four, in units of $1/20$, are weakly increasing between zero and
40. Triangulate by unit cubes and order of fractional parts, as in
[the original cut check](../../a17/cover13.md#rounding-a-column).
There are $2\cdot40^4$ starting simplices per profile.
Each difference stays between consecutive integers in these units,
so every circular distance and profile cost is affine there.

For each vertex store a bitmask of acceptable cuts for each row.
In profile 0 a second mask contains the exception bit if (1) is
certified, computing each $w$ rounded **up** to multiples of
$10^{-8}$. This exception holds on the whole simplex when it holds
at all vertices, by convexity of $w$ on the affine distance
intervals. Every cut condition for a fixed row is affine. The
verification requires a common bit on one row at all five vertices.
If absent, bisect a longest edge, verify exact representability of
the midpoint and require both children to pass. The largest attained
depth is 19.

Coordinates are stored in units of $1/(20S)$ with $S=2^{18}$.
Profile costs are exact in units of $1/(10000S)$. The squared
edge lengths used in bisection are bounded by $5(40S)^2<2^{50}$.
All sums of costs and their integer multiples in the tests have
magnitude below $10^5(10000S)<2^{48}$. In rounding $w$, with
$z\le20S$, the numerator $10^8\cdot52z^2$ is below $2^{78}$
and uses signed 128-bit arithmetic. Denominators are below
$52(20S)^2<2^{51}$ in signed 64-bit arithmetic. The program
rejects builds with assertions disabled.
