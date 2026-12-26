# Pure Hadamard blocks with another varying block

Work after [the linear reduction and classification](mixed.md),
including the replacement of lone outliers and splitting off
common axes. Call a pure Hadamard four-space (one where every
pair of distinct frames is H) a **primary block** if it has a
class of size three. The two other layers may or may not have
the same frame. As before call a pure block with classes of
sizes $2,2,1$ a **supplement**. Here a *remaining block* means a
varying block other than a primary or a supplement.

**Theorem.** Suppose at least one primary and at least one
remaining block occur on the five layers under consideration.
The five layers cannot have span below $1/2$, except possibly
in the case of two primary blocks with the exceptional three-space
of split $3,2$. This last case is outside the present argument.
In particular we allow **two** primary blocks with any other
remaining block, and **one** primary with any remaining blocks
and any supplements.

## 1. Treating prescribed lifts as common coordinates on a pair

By [the mixed incidence argument](mixed.md), each primary has
charge at most 24, as does each supplement. Thus the remaining
blocks alone must lose less than four. Let $T$ denote an
exceptional $3,2$ three-space, and $F$ the mixed four-space HDO
on $2,2,1$. There is either one remaining block or a pair
$F+F,F+T,T+T$. Denote the available loss after deducting the
remaining blocks' losses from four by $C_0$.

On each of the ten pairs, in each primary use the four doubled
shift differences in the common frame if it agrees on the pair.
If the frames differ, take **either** frame and **either**
complementary lift as in the
[three-layer-frame argument](../../a17/rotation/block.md).
All these choices can be made independently. In the chosen frame,
translate first the opposite site by any integer translation
realizing the desired lift, then use the integer grid on the
chosen side to round the four coordinates. Any parity flip in
this block uses one coordinate of this latter grid. It leaves
the lift modulo two unchanged. After the choices on all blocks
and any necessary parity flip, simultaneous correction of both
site parities is possible on an originally shared axis, which
exists by the [pair argument](../../lead/line/blocks.md).

Hence when making the preliminary and final **scalar** estimates
on a pair one may include these four coordinates in the common
internal axes, separately for each primary and for each choice
of lifts. They participate in the squared sum $Q$, maximum
residual $m$ and the ordinary flip allowance $4(1-m)$. Any
further H comparison charged a fixed two in a remaining block
still saves $2(1-m)$ in this allowance, by the argument of
[mixed.md](mixed.md). With supplements the
[scalar proof for supplements](supplement.md) similarly applies,
including the quadratic allowance, which can use any of the
same flips.

We now verify that the *loss* of each primary controls the
preliminary scalar budget on the four prescribed coordinates.
Use $W_d(t)=(d+4)t^2/(d+4t)$ and
$p_d(t)=2(1-W_d(t)-W_d(1-t))$, where $0<d\le2$. The preliminary
charge is the sum of $W_d$ on the primary coordinates of each
pair, minimized over the allowed frames and lifts. Call their
total subtracted from 24 the loss $L^{(w)}$ of this primary.
Label its triple $A=\{0,1,2\}$ and the other layers
$B=\{3,4\}$. In frame $U$ write $P_U(e)$ for the sum of $p_d$
on the four doubled differences, unaltered by a complementary
lift. As in the
[original loss proof](../../a17/rotation/block.md#distance-charges-and-loss)
it is a pseudometric on the labels, since $p_d$ is symmetric,
concave and zero at its ends.

The following accounts reproduce that proof for the required
$d$.

* On the $A$ triangle its charge subtracted from eight is at
  least $P_A(e)/2$ on any of its edges, by convexity and the
  perimeter bound of two in one coordinate.
* Each edge $ik$ joining $A$ to $B$ loses at least $P_U(ik)/4$
  from two for either frame on the pair, by averaging the lifts.
* Edge $34$ loses at least $P_A(34)/4$ from four. For different
  frames it loses at least two and $4p_d(1/2)=4d/(d+2)\le2$.
  If they have a common frame $B$, it loses at least $P_B(34)/2$.
  In $B$ coordinates the doubled difference is an odd-integer
  vector plus errors of absolute sizes $r_i=1-t_i$. The odd
  vector transforms to integers in frame $A$. By the
  pseudometric inequality $P_A(34)\le4\sum_i p_d(r_i/2)$,
  and $p_d(r/2)\le1-W_d(1-r)$ since the right side minus
  the left is
  $$
  \frac{2r^2[d^2(3-2r)+2d(r^2+6-6r)+8(1-r)(2-r)]}
       {(d+2r)(d+4-2r)(d+4-4r)}\ge0 .
  $$

Consequently $L^{(w)}\ge P_A(e)$ for any edge with at least
one end in $A$. For a triangle edge use the two paths through
$3,4$ in addition to the triangle loss. For a cross edge use
its own quarter and three paths through the other labels,
with the triangle paying for two of the paths' legs. On $34$
in a common frame the direct half and the paths through $A$
give $L^{(w)}\ge P_B(34)$. For different frames $L^{(w)}\ge2$
suffices for any frame. These are all the prescribed frames
needed for the final charges.

## 2. Scalar profiles

Write $b_e$ for a primary's final charge using $f$ in the
four coordinates. For triangle edges take the sum in $A$,
on cross edges the smaller sum of the two lifts in $A$.
Charge $b_{34}=4$ throughout. This last charge is always
sufficient since $f\le1$. All other columns and the remaining
blocks use the same charges as in the proofs listed below,
with the indicated profile changes. A supplement contributes
its four [binary columns](supplement.md).

| Remaining blocks | Preliminary $d$ on common and primary coordinates | Final profile $f$ | $C_0$ at most |
|---|---:|---|---:|
| One $T$ | $16/9$ | [profile 0](../three/pair.md#budgets) | $7/3$ |
| One other block except DHO below | $39/25$ | profile 0 | $19/9$ |
| One four-space DHO on $2,2,1$ | $39/25$ | [profile 1](../three/pair.md#budgets) | $14/9$ |
| $F+F$ | $1/3$ | [profile 2](double.md#common-costs) | $2/9$ |
| $F+T$ | $4/9$ | profile 2 | $4/9$ |
| $T+T$ | $5/9$ | [profile 3](../../lead/line/double.md#a-piecewise-linear-charge) | $2/3$ |

Profiles 2 and 3 here are the tenths profiles of the two
double-block proofs, numbered locally. For each table row
Section 1 supplies the same preliminary loss control for any
prescribed primary coordinates as for common columns. Thus the
scalar conversions apply with the same $C_0$ bound. In detail:

* For one $T$ use [the three-space scalar proof](../../a17/three/scalar.md),
  retaining the actual mixed cost there and $(t^2+t)/2$ on the
  within-group axes in $T$. With just one primary this gives
  exactly the charges of the
  [coupled proof](../../lead/line/coupled/README.md), so its
  weighted seven-column and block argument applies unchanged.
  If a supplement occurs, four of those seven common columns
  are its binary columns. The
  [supplement check](supplement.md#scalar-bounds-when-exactly-one-supplement-differs)
  for one $T$ already uses these profiles with six other
  common internal axes, now including four prescribed lift
  coordinates of the primary. This finishes the first row.
* For every other single block use
  [the mixed scalar estimates](mixed.md#the-ten-common-columns).
  A remaining block of dimension $s$ leaves $13-s$ common
  internal axes, including the primary coordinates.
  For $s=2,3$ the scalar tests apply by relaxation.
  On within-class pairs the number of additional shared axes
  is at most four, with no residual cost. On cross pairs
  the residual cost is at most $11/9$ and there is at most
  one such shared axis. The tests for up to four additional
  axes and up to one respectively still apply. Indeed the
  lower bound forcing $m>.8$ uses the upper bound on this
  number and the slab inequalities for $h=0,b$ hold at all
  intermediate $h$ by linearity. On all additional shared
  axes the final charge is $t$, retaining their cut bounds.
  The supplement test uses the mixed rows for $s=4$ and the
  extra small primary rows of [supplement.py](supplement.py)
  for $s=2,3$, all with the stated profiles.
* For two remaining blocks use the scalar arguments of the
  linked double-block proofs. A supplement cannot then fit.

Thus $8\le4D+v^2$ is paid by these charges on each pair,
strictly exceeding eight if heights differ by the usual
stretching. When every remaining block is charged by its
stated aggregate bound, the sum of all primary losses
$L=24-\sum_e b_e$ and common losses $6-\sum_e f(t_e)$
is at most $C_0$. We prove next that primary losses are
nonnegative, and round each primary.

## 3. Rounding a primary block

We use the [four-column parity inequality](../../a17/rotation/finite.md#capturing-odd-distances)
and its exact mesh, with $F(t)$ there set to our profile $f(t)$.
In each column in frame $A$ mark a shortest triangle edge by
$c_e=0$ and the other two by $c_e=1$. Let $H$ be the sum of
these marks on the triangle and put
$$
 X_e=H_e\ (e\subset A),\qquad X_{ik}=2\ (i\in A,k\in B),
 \qquad X_{34}=4 .
$$
We have $\sum X_e=24$. In triangle order $01,02,12$ the patterns
of $H$ up to relabeling are
$$
 (0,4,4),\quad (2,2,4),\quad (1,3,4),\quad (2,3,3).
$$
Call the first two even, the others odd. For an even pattern
$X$ is the sum of four balanced cuts. In the first case use
words $0000,0000,1111,0011,1100$ and in the second use
$0000,0011,1100,0101,1010$.

For one column let $q_e=f(t_e)-c_e$ on the triangle.
For one outside phase $y$ put
$h_i=1-f(t_i)-f(1-t_i)$ for its distance $t_i$ to triangle
point $i$. In all four profiles each $h_i\ge0$ by the knots.
Put
$$
 \ell(y)=-\sum_{e\subset A} q_e+\sum_{i\in A} h_i,\qquad
 \ell=\min_y\ell(y).
$$
Then $L\ge\sum_{\rm columns}\ell$, by averaging the complementary
lifts on each cross edge, once for each of the two outside labels.
The [checker](primary.py) uses the
[single-column maximization](../../a17/rotation/finite.md#exact-single-column-maximization)
with $120000$ units per cost and distances in units of $1/240$.
In particular it verifies $\ell\ge0$, also for profile 3
where $f(t)$ can exceed $t$. All inequalities below are affine
on those mesh cells for fixed outside candidates. A threshold
on the shortest distance $s$ at a multiple of $1/20$ is a mesh
boundary, so we may restrict to either closed side in taking
the maximum. Checks for tenths profiles use the same mesh with
the interpolated twentieths inserted.

**Odd patterns.** Write $G_e(c_e)$ for the expression in
inequality (3) of the linked parity proof, in one column and
for the given outside label. On each odd triangle edge that
inequality bounds the sum of the two absolute imbalances from
below by $2-\sum_{\rm columns}G_e(c_e)$. For profiles 0,1 the
checker verifies on each column, for any two triangle edges,
$$
 \ell(y)\ge .47(G_e(c_e)+G_{e'}(c_{e'})).
$$
Use this on the two odd edges, assigning multiplier $.47$
to each for each outside label. The incident sum of multipliers
is at most $.94\le1$. By inequalities (2) and (3) of that proof
this gives $L\ge4(.47)=1.88$. For profiles 2,3 use one odd edge,
for which $\ell(y)\ge.4G_e(c_e)$. Thus $L\ge.8$. These bounds
exclude all odd patterns except possibly one primary in
profile 0 with remaining block $F$, since every other available
$C_0$ in the unsettled rows is at most $14/9$ for profiles 0,1
or $2/3$ for profiles 2,3.

**Positive errors.** On profiles 0,1 the checker verifies
$$
 f(s)\le.311\ell,\qquad
 \begin{cases}
 f(s)\le.2\ell & s\le.4,\\
 \ell\ge.8 & s\ge.4 .
 \end{cases}
$$
Call a column regular if its shortest triangle distance is at
most $1/2$ and the other two are at least $1/2$. In regular
columns $f(s)\le.25\ell$. In irregular columns $\ell\ge1$.
Only the shortest marked edge can have positive error.
Consequently
$$
 \sum_e(b_e-X_e)_+\le.311L,
$$
with coefficient $.25$ if $L<1$ and $.2$ if $L<.8$.
For profiles 2,3 the checker verifies $\ell>2/3$ for
$s\ge.35$ and $f(s)\le\ell/6$ for $s\le.35$. Hence the last
display holds with $1/6$ for both profiles.

**Four vertices.** In profiles 0,1 for an even pattern
$$
 \sum_{e\subset U} b_e\le\sum_{e\subset U} X_e
 \qquad(|U|=4).
$$
If $U$ contains the triangle, the triangle charge is at most eight
by $f(t)\le t$, and the three cross charges are at most two
each. Otherwise write
$U=\{i,j,3,4\}$. In each column where $ij$ is marked one,
$q_{ij}\le0$. When marked zero with $s\le.6$ we have
$q_{ij}\le h_i+h_j$ for either outside label by the mesh test.
These bounds suffice by averaging the two lifts if there is
no column marking $ij$ zero with $s>.6$.

If there is such a column, the mesh test gives $\ell\ge1.2$.
All other columns are regular since $C_0\le19/9<1.2+1$.
Now use the [four-point check](../../a17/rotation/finite.md#final-enumeration),
run again for our two profiles. In detail change the mark on
$ij$ to one in this exceptional column to obtain odd total.
Use multiplier $1/10$ on $ij$ for each outside label.
The test gives
$$
 10(q_{ij}-h_i-h_j)+G_{ij}(c_{ij})\le0
$$
in the other columns and the same inequality with
$-G_{ij}(0)$ in the exceptional one, keeping $q$ at its
original value. Since $G_{ij}(1)=2-G_{ij}(0)$, summation
and the odd parity inequality give the claimed four-vertex
comparison.

## 4. All even patterns

Now use the four cuts of each primary together with the
ordinary common-column cuts.

* For two remaining blocks use the corresponding double-block
  proof. The primary error per edge and the sum of its positive
  errors are both at most $L/6$. These suffice for the bounds
  $3L/17,12L/17$ of [the mixed double proof](double.md) and
  $L/2,3L/2$ of [the two-triple proof](../../lead/line/double.md).
  Thus the counts and deficits arguments there are unchanged.
* For a single remaining block use the
  [star test](mixed.md#rounding-a-star) on common columns
  outside the primaries with profile 0, except when DHO
  on $2,2,1$ requires the cited profile 1 test.
  If $C_0\le1$ the combined error is at most $.311C_0$
  per edge. A remaining [plane](../../lead/line/README.md#the-remaining-split)
  has $C_0\le.4$, giving error below $2/15$ and the same
  contradiction by its counts. A [three-space with three classes](../three/README.md#balanced-cuts-and-parity)
  has $C_0\le1$ and needs error at most $1/2$. Its proof
  needs only the count upper bound 66 until equality forces
  all cuts balanced. A [non-H four-space](README.md#excluding-all-rows)
  similarly needs only error at most $1/2$ and count sum at
  most 60 with parity, using its chosen four-vertex test only
  once all cuts are balanced. Choose the complementary star
  center as in the mixed proof.
* For the [mixed four-space counts](mixed.md#the-counts) with
  $C_0\le1$ the relevant triangle error is at most
  $3(.311)<1$, which still forces the sum of its counts
  to be at least 16. All other count bounds there for
  $C_0\le1$ still hold. For DHO on $2,2,1$ with profile 1
  use error
  $$
    \max\{.332(14/9),.614+.311(14/9-1.49)\}<2/3.
  $$
  In the remaining high-loss cases HDO, HOP and HXX, if no
  row with minimum loss at least $1.25$ occurs, the error is
  at most $.311C_0$. This is below $2/3$ for HDO and below
  $.56$ for HOP and HXX. If one such row occurs with minimum
  $l$, the remaining loss is at most $C_0-l<1$. Thus each
  primary contributes at most $.25L$ per edge, or $.2L$
  when the remaining loss is below $.75$. These fit exactly
  the coefficients $.30,.205$ used for the other columns
  in the star calculation. Hence the same star and total
  bounds hold. The strict four-vertex arguments continue to
  apply by Section 3, since the height column remains among
  the ordinary columns.

These finish every case with all even patterns.

## 5. One odd pattern and remaining block F

One primary may have an odd pattern in profile 0 with
$C_0=19/9$. Its loss is at least $1.88$. All other losses
sum to at most $19/9-1.88<.232$, including the loss of
another primary if present. Thus the remaining six common
cuts (including the four of any other primary) have total
error at most $.205(.232)<.05$ per edge. Each ordinary
cut is balanced, since otherwise the column sum is at most
$4+6(.05)$, contradicting loss below $.232$.

Write $N$ for the sum of those six balanced cuts and use
the nominal $X$ of Section 3 on the odd primary. On $F$
label its classes $R,S,V$ with sizes $2,2,1$ and comparison
types HDO in order $RS,RV,SV$. The minimum required counts
$B_e$ for $N_e+X_e$ are respectively
$$
 4\text{ within a class},\quad
 6\text{ on }RS,\quad 6\text{ on }RV,\quad 7\text{ on }SV .
$$
Indeed the combined errors are at most $.311 C_0<2/3$
per edge and the same count estimates as before apply.
Put $Y=N+X-B\ge0$. The maximum contribution of $F$
on each edge is $8-B_e+u_e$ with $u_e=2/9$ on $RV$,
$1/3$ on $SV$ and zero otherwise. On the triangle $Z$
consisting of $R$ and $V$ the sum of deficits from this
maximum is at least one by the perimeter of their shared
axis. Therefore every nonnegative weight $\lambda$ must
satisfy
$$
 0\le \lambda\cdot(b-X)+\lambda\cdot(Y+u+.05\mathbf1)
       -\min_{e\subset Z}\lambda_e. \tag{1}
$$
This inequality is strict for any nonzero weight since the
errors on the other six columns are strictly below $.05$.

The [integer check](primary.py) uses the triangle labels
$0,1,2$ for the odd primary. For each of its two odd patterns
it tries all 30 labeled placements of $F$ and all
$\binom{15}{6}=5005$ multisets of six balanced cuts.
There are 22 survivors with $Y\ge0$. For each survivor
take the finite list of weights and multipliers in the
function *candidates*. For one such row the
[parity test](../../a17/rotation/finite.md#final-enumeration)
gives
$$
 \lambda\cdot(b-X)\le
 \frac1{2S}\sum_{e\subset A}(4-H_e)M_e
 -\sum_{ij,k} z_{ij,k},
 \qquad S=120000.
$$
Here $M_e$ is the maximum of the scaled expression (4) of
the linked proof over columns choosing $e$ shortest, using
the larger of the regular and irregular bounds. The row
supplies the ten entries of $\lambda$ in lexicographic
order, then six multipliers ordered first by outside label
and then by triangle edge. The test verifies nonnegativity
and the multiplier restrictions including the incident sums.
With this upper bound the right side of (1) is nonpositive,
the final contradiction. The test clears denominators by
$180(2S)$ and uses signed 64-bit integers. All coefficients
are at most 400. Even bounding the scaled single-column
sums by $30(2S)400$ and multiplying by $4\cdot180$ gives
less than $2^{42}$.

## Reproduction

The extra checks are included in [the combined replay](replay.sh).
For these two scripts alone, at repository root run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 15 venv/bin/python -B sprint/a53/four/supplement.py
taskset -c 15 venv/bin/python -B sprint/a53/four/primary.py
~~~

The [combined log](replay.log) contains the four 1693-vertex
checks and the 22 surviving odd patterns. This proof also
uses the cited results, including the coupled argument in
the single $T$ case.
