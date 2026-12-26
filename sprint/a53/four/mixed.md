# Allowing mixed Hadamard comparisons on four-spaces

**Theorem.** In [the independent block theorem](../../lead/line/blocks.md)
allow also any number of four-spaces. For each five layers of
span below $1/2$, consider each such block on the five layers.
Call a pair of distinct frames **H** if their relative matrix is
a Hadamard matrix divided by two. The result holds provided each
four-space on which **all** distinct frames are H either has just
one frame, or has one frame occurring four times.

Thus one may have many H pairs within a block, including a triple
of different frames with all three pairs H, as long as another
distinct frame is present outside that triple. As in the original
theorem, the decomposition may depend on the five occurrences.

The reduction below also applies without the restriction and
identifies the outstanding configurations for this argument. They
have at least one four-space of type H or HHH, where only H
comparisons occur between distinct frames, with sizes $3+2$,
$3+1+1$ or $2+2+1$.

## Incidences and losses

Apply the [frame replacement and split](../../lead/line/blocks.md)
and [four-dimensional incidence argument](README.md).
In the coordinates of a fixed four-frame, the possible H
neighbors are exactly two frames. Indeed the eight sign lines
of unit vectors $(\pm1,\pm1,\pm1,\pm1)/2$ split by the parity of
the number of minus signs. Within each set of four the lines
are perpendicular. Across the two sets the absolute dot product
is $1/2$. Consequently H with equality added is an equivalence
relation on frames, each class of size at most three.

The [incidence checker](list.py) now uses all lines of
[its output](list.log). It runs over all partitions of the
distinct frames into H classes of sizes at most three, using
restricted growth strings. H edges cannot have either common axes
or forced zero entries. Moreover, if two frames are H and one
shares an axis with a third, the other frame relative to the
third has some entry of magnitude $1/2$. If that pair has no
shared axes and is not H, its cost is at most $4/3$ by the
[four-dimensional estimate](cost.md), since a matrix of
denominator five cannot have such an entry. Thus it can be
marked O instead of X. These are all the extra incidence tests.

The linear pair cost bound still holds in the presence of H pairs.
For each H comparison the nearer of the two integer-grid residuals
has absolute coordinates summing to at most two, by comparing the
sum of squares with the simultaneous coordinate complements. Thus
its squared length is at most $2m_*$, where $m_*$ is the maximum
residue over all axes in the first frame before the parity flip.
If $j$ is the number of H comparisons on this pair and $c$ the
total block cost including two for each H, we obtain
$$
 7<4D\le c+Q+(4-2j)(1-m_*).
$$
For $j\ge2$ the linear bound $4D\le c+\sum t$ follows immediately.
For $j=1$ the other differing blocks use at most eight dimensions.
Their cost is at most three. Indeed with two additional four-spaces
it is at most $72/25$, with one at most $36/25+11/9$, and with
none at most $22/9+2/5$. Hence $Q>2m_*$, again sufficient.
For $j=0$ use [the earlier bound](README.md#pair-costs).

Now use the loss from the upper budget 24 on a four-space.
The following table covers all remaining mixed types after the
[non-H cases](README.md) and types H and HHH. The extra letter H
has bound two and no shared axes. On three classes $A,B,C$ use
pair order $AB,AC,BC$, permitting exchanges of equal class sizes.
Write $C_0$ for the excess above 20 on this block.

| Sizes | Types | Upper bound on $C_0$ |
|---|---|---:|
| $3,1,1$ | HOD, HOP, HPO, DHO | $1$ |
| $2,2,1$ | OHP, PHO, XHX, ODH | $7/9$ |
| $2,2,1$ | HOP | $22/15$ |
| $2,2,1$ | DHO | $14/9$ |
| $2,2,1$ | HXX | $116/75$ |
| $2,2,1$ | HDO | $19/9$ |
| $2,1,1,1$ | all survivors in the log | $2/5$ |

For HXX the listed bound uses one further saving. At most one
of the X comparisons is the actual order-five exception, since
a product of two denominator-five matrices has odd denominator
and cannot be H. Thus from the log's $792/450$ subtract at
least $2(36/25-4/3)$.

The loss is $4-C_0$. Outside types H and HHH every varying
block loses at least $5/3$. Among mixed four-spaces only HDO
on $2+2+1$ can lose less than $7/3$. So if a mixed four-space
occurs and another block varies, the only possibilities are
two such HDO blocks or one HDO with an exceptional $3+2$
three-space. These cases are [excluded separately](double.md).
This leaves one varying four-space.

## The ten common columns

Use $a=39/25$, $w(t)=(a+4)t^2/(a+4t)$ and
$p(t)=2(1-w(t)-w(1-t))$ as in
[the earlier conversion](README.md#converting-and-rounding-the-ten-common-columns).
For a pair write $b$ for the number of shared axes in the
four-space, $c$ for its remaining cost, $I$ for the nine common
internal axes and $J$ for these $b$ axes. Put $Q=\sum_{I\cup J}t^2$
and $m=\max_{I\cup J}t$. Write $v=2$ on H pairs and $4$ otherwise.
The preceding H saving permits replacing $m_*$ by the possibly
smaller $m$ in the parity term. On other pairs one can flip on
any shared axis. Hence
$$
 7<4D\le c+Q+v(1-m),\qquad Q>r+vm,\qquad r=7-c-v.
$$
The possible $(r,b,v)$ can be relaxed to
$$
 (3,4,4),\ (13/5,2,4),\ (16/9,1,4),\ (a,0,4),\ (3,0,2).
$$
Since $r\ge a$, $w$ covers the parity allowance and gives
$\sum_I p(t)+\tfrac12\sum_J p(t)\le C_0$ by the circle loss
bounds. The same monotonicity argument gives $m>.8$.
Indeed $Q\le13m^2$ excludes $m\le.5$ for all five triples,
and $((r+vm)/m^2-b/2)p(m)>19/9$ at $.8$.

Use [profile 0](../three/pair.md#budgets) on the common columns
unless handling DHO on sizes $2,2,1$, when we use profile 1.
The profile is the piecewise linear charge $f$ in the linked
table. Here its validity follows from the following scalar
argument with $C=19/9$ or $14/9$ respectively. It gives
$$
 4D\le c+\sum_I f(t)+\sum_J t.
$$
Also $f$ on the stretched height pays for its squared gap.

For $.8\le m\le.98$ split into slabs $[l,u]$ of width $.001$.
Require $\alpha,\beta\ge0$ with
$$
 f(t)-(1+\alpha)t^2+\beta p(t)\ge0\quad(0\le t\le u)
$$
and for $h=0,b$
$$
 \alpha(r+vl-hu^2)-\beta(C-hp(u)/2)
 \ge v(1-l)-hu(1-u).
$$
These suffice by summation, since on an extra shared coordinate
the remaining term $t-(1+\alpha)t^2+\beta p(t)/2$ is concave
and minimized at zero or $u$. Thus one needs only test the two
possibilities for taking $b$ times its minimum. The
[rational checker](mixed.py) finds such parameters as follows.
Take $\beta$ as the smaller of the two upper bounds in the last
display and impose the first inequality for both bounds, at the
knots through $u$ and at $u$ itself. This suffices by concavity
between knots. The resulting linear inequalities in $\alpha$
together with nonnegativity of both bounds give nonempty intervals.

For $m\ge.98$ set $\alpha=(1-m)/m\le1/49$ and
$\beta=.7\alpha$. Through $.95$ the first comparison holds
by the knot checks at $\alpha=0,1/49$. Above $.95$ use $f(t)=t$,
also used throughout on $J$. The excess over $Q$ is at least
$\alpha(Q-.7C)\ge v(1-m)$, since $.7C<a$. This completes
the conversion.

## Rounding a star

Use the following for profile 0. Distinguish any one site and call
its four incident edges the star, with the six other edges forming
a complementary $K_4$. On each common column including height put
$q_e=f(t_e)$ and $L=6-\sum q_e\ge0$. Thus $\sum L\le C_0$.
There exists a nontrivial cut with indicators $z_e$ meeting one
row of this table, where errors mean $q_e-z_e$. When balanced
it also satisfies $\sum_{K_4}q_e\le\sum_{K_4}z_e$.

| Minimum $L$ | Maximum star error | Maximum other error |
|---:|---:|---:|
| 0 | $.205L$ | $.205L$ |
| .75 | $.30L$ | $.30L$ |
| 1.25 | .400 | .730 |
| 1.335 | .4325 | .760 |
| 1.37 | .510 | .843 |
| 1.43 | .526 | .857 |
| 1.53 | .540 | .880 |

[star.cpp](star.cpp) verifies this by the same ordered-simplex
proof as [the earlier cut checks](../three/pair.md#integer-checks).
Fix the star center at zero and sort the other phases, so only
one phase ordering up to symmetry is needed. There are $40^4$
initial simplices. Costs are affine on each and the checker tests
for a common row and cut at the five vertices, bisecting a longest
edge as needed. The same integer units and size bounds apply.
The deepest bisection level is 29, with every midpoint exact.

Write $N_e=\sum z_e$ over columns. If $C_0\le1$ the positive
error per edge is at most $.30C_0$. In general, if none of the
last five rows occurs the same conclusion holds. If one occurs
with minimum $l$, all remaining columns contribute at most
$.30(C_0-l)$ in total error per edge, or $.205(C_0-l)$ if
$C_0-l<.75$. Substitution gives these bounds.

* For HDO on sizes $2,2,1$, with $C_0\le19/9$, total error is
  below one on every edge and below $2/3$ on each star edge.
* For HOP and HXX on those sizes, $C_0\le116/75$. Total error
  is below one on every edge and below $.56$ on each star edge.

For DHO on these sizes use the [profile 1 check](../three/pair.md#rounding-one-column)
instead, with total loss $14/9<1.63$. Thus the first four rows
of that check suffice, giving error below $2/3$ per edge by
$\max(.332(14/9),.614+.19(14/9-1.49))<2/3$. All balanced
cuts satisfy the $K_4$ test for every choice of distinguished site.

## The counts

In every application take the singleton as the star center for
sizes $2,2,1$. For $3,1,1$ take the singleton opposite the $K_4$
used below. For four classes any center suffices.
Using $N_e\ge8-b-c-\text{error}$ and integrality, the table
implies the following minima.

| Type | Within class | H, D, P | O, X |
|---|---:|---:|---:|
| Minimum count | 4 | 6 | 7 |

Here the high-loss HDO, HOP, HXX cases need the better bounds
only on the star. The total is at most 60 with equality only if
every cut is balanced. The odd counts form a cut, by the parity
of the vertices' binary words. On a $K_4$ complementary to the
star, if all cuts are balanced then the sum of counts plus the
block upper bound on that $K_4$ must **strictly** exceed 48.
Indeed unequal heights there give strict demand by stretching.
For equal heights its actual height charge is zero whereas every
balanced cut separates some pair there.

* Sizes $3,1,1$ have $C_0\le1$, so the three counts on the
  large class sum to at least 16 by its block cost at most eight,
  rounding error at most $.9$ and parity. HOD and HOP then need
  at least $16+3(6)+3(7)+6=61$. In HPO and DHO the minimum sum
  is 59. An odd count between the singletons would require at
  least three further odd counts across their six edges to the
  large class, impossible. The singleton pair takes the only
  excess, so all cuts are balanced. Use the $K_4$ of the large
  class and the endpoint of the P or D comparison to it. Its
  count sum is 34 and its block contributes at most
  $8+4+3(2/5)$ or $8+2+3(11/9)$ respectively, both below 14.
* Sizes $2,2,1$ of type XHX require at least
  $2(4)+6(7)+2(6)=62$. In OHP and ODH the minima sum to 60
  but the path through the singleton has even counts, contradicting
  odd counts between the doubled classes. For HXX the sum of
  minima is $2(4)+4(6)+4(7)=60$, so the doubled classes have
  count sum 32 on their $K_4$ and all cuts are balanced.
  In PHO, DHO, HOP and
  HDO the minimum sum is 58. In the first four vertices all six
  minima are even, so all their counts are even too. A nontrivial
  parity cut there would cost three extra units. The star edges
  must therefore have common parity, using both remaining units
  since two minima are even and two odd. Thus again the $K_4$ has
  count sum 32 and all cuts are balanced. Its block contributes
  at most 16. For H this is $8+4(2)$, for D it is
  $8+2+4(11/9)$ and for P it is $8+4+4(2/5)$. This contradicts
  the strict $K_4$ inequality.
* Sizes $2,1,1,1$ have a within-class count at least four and
  nine cross counts at least six. At least two of the latter
  have type O by the incidence list. The total would have to
  be exactly 60 with two odd counts, impossible for a cut.

This proves the claimed theorem. The remaining pure H and HHH
situations, including combinations with other blocks, are outside
the statement. See the [supplement](supplement.md) and
[primary block](primary.md) extensions.

## Reproduction

Run `sh sprint/a53/four/replay.sh` at repository root for all
the four-space checks, including the
[four-space cost test](cost.md) and [profile 1 replay](../three/pair.md#integer-checks).
The [combined log](replay.log) gives the results.
Here are the individual steps added for the mixed cases.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 15 venv/bin/python -B sprint/a53/four/list.py
taskset -c 15 venv/bin/python -B sprint/a53/four/mixed.py
taskset -c 15 venv/bin/python -B sprint/a53/four/double.py
taskset -c 15 g++ -std=c++17 -O3 -ftrapv -Wall -Wextra sprint/a53/four/star.cpp -o sprint/a53/four/star
taskset -c 15 sprint/a53/four/star
~~~
