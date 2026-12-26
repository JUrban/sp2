# Independent rotations on four-spaces without Hadamard pairs

**Theorem.** In [the independent block theorem](../../lead/line/blocks.md)
allow also any number of four-dimensional blocks. On each four-space
suppose no two frames are related by a Hadamard matrix divided by
two. The sharp upper number density remains four. More precisely
any interval of length below $1/2$ contains at most four layers.

As before the hypothesis need hold only for each five layers in
such a short interval, and the decomposition may depend on the
five. This retains arbitrary smaller independent blocks, arbitrary
shifts, repeated heights and arbitrary numbers of layers outside
the five under consideration.

The [extension to mixed Hadamard comparisons](mixed.md) weakens
the four-space restrictions further. The
[supplement argument](supplement.md) then allows pure Hadamard
blocks with classes of size at most two. The
[primary block argument](primary.md) handles size-three classes
in combination with other varying blocks. To replay the checks
in this directory run `sh sprint/a53/four/replay.sh` from the
repository root. The [combined log](replay.log) records the results.

## Pair costs

Suppose five layers of span below $1/2$ occur. Follow the
[proof for smaller blocks](../../lead/line/blocks.md), including
slight stretching of the heights in doubled coordinates. For a
pair split off all its shared axes. On the remaining blocks take
the plane and three-space costs as before. In a remaining
four-space there are no shared axes and the [cost theorem](cost.md)
gives at most $36/25$. Write $p,b,k,r$ for the numbers of
planes, ordinary and exceptional three-spaces, and four-spaces
on this pair. Then
$$
 c=2p/5+5b/6+11k/9+36r/25,
 \qquad s=13-2p-3(b+k)-4r\ge1
$$
where $s$ counts all shared axes. The preliminary averaging argument
giving $s\ge1$ had no block hypothesis. For $r=0$ the linear bound
$4D\le c+\sum t$ was already proved there, where $D$ is the squared
internal minimum and $t$ ranges over doubled circle distances on
the shared axes.

For $r>0$ the same conclusion follows. With $m$ the maximum
residue on all axes before the parity flip and $Q$ the sum of
squares on shared axes,
$$
 7<4D\le c+Q+4(1-m),\qquad 13/20<m\le1.
$$
If $c\le3$, use $Q>4m$ and $\sum t\ge Q/m$. If $c>3$ apart from the one refinement below,
$4D\le c+sm^2+4(1-m)$, impossible by convexity on $[13/20,1]$.
For detail, the only possibilities with $c>3$ are listed below,
where ordinary and exceptional triples are combined and the larger
cost used to bound $c$.

| $r$ | $b+k$ | $p$ | $s$ | Upper bound on $c$ |
|---:|---:|---:|---:|---:|
| 3 | 0 | 0 | 1 | $108/25$ |
| 2 | 1 | 0 | 2 | $72/25+11/9$ |
| 2 | 0 | 1 | 3 | $72/25+2/5$ |
| 1 | 2 | 0 | 3 | $36/25+22/9$ |
| 1 | 1 | 1 or 2 | 4 or 2 | $36/25+11/9+2p/5$ |
| 1 | 0 | 4 | 1 | $76/25$ |

There is one refinement for $r=1,b+k=1,p=1$, where $s=4$
and $c$ could slightly exceed three. This requires $k=1$.
Use the exceptional saving from the smaller-block proof to
replace $4(1-m)$ by $(4-3/5)(1-m)$. Since $c\le3+3/5$,
$Q>(4-3/5)m$ and again the linear bound follows. Thus the
convexity exclusion above is used on the other rows only.

## Axis incidence in one four-space

Align a lone outlier with four equal frames on any block, as in
the smaller-block argument. No Hadamard pair is created. Remove
axes common to all five frames of each block. Consider a remaining
four-space. Group equal frames into classes and denote their sizes
by $n_i$. For a line shared by $s$ layers the total cost is at most
$g(s)=\lfloor s^2/4\rfloor$ by the semicircle cut.

For distinct frames use the following upper bounds in addition
to their shared axes. The term *zero* means the change of frame
on the remaining axes has a known zero entry.

| Type | Shared axes | Extra bound | Reason |
|---|---:|---:|---|
| X | 0 | $36/25$ | Four-space estimate |
| O | 0 | $4/3$ | A zero excludes the order-five exception |
| D | 1 | $11/9$ | Three-space estimate |
| R | 1 | $5/6$ | A zero excludes the exceptional triple |
| P | 2 | $2/5$ | Plane estimate |

Indeed the order-five exception has no zero entries. Each
nonintegral column has all residues nonzero modulo integers
because the generator has full support, and an integral column
would give a shared axis.

The [enumerator](list.py) bounds the total four-space contribution.
The following describes the non-Hadamard part, obtained by taking
every frame class to be in its own Hadamard class. In the
[output](list.log), ignore lines containing type H.
For each axis shared by distinct frame classes record the subset
of classes containing it. These subsets form a multiset, each
entry of size at least two and excluding the full set of classes.
No class occurs more than four times and no pair more than twice.
Furthermore any axis outside a frame is perpendicular to at most
two axes of that frame, since three would force coincidence with
the fourth. Intersecting supports of distinct lines force
perpendicularity. Thus when appending an axis we check both this
restriction for the new axis and for all previous axes against
the enlarged incidence lists. These are necessary conditions only.

For a pair of classes, an axis in each but not the other, both
belonging to a third frame, forces a zero. This excludes the
two-shared-axes case, since a two-dimensional orthogonal matrix
with a zero would add both residual axes to the shared list.
Starting with $4\sum_i g(n_i)$ for within-class contributions,
each support $T$ adds
$$
 g\left(\sum_{i\in T}n_i\right)-\sum_{i\in T}g(n_i).
$$
Finally add each listed extra bound times $n_i n_j$.
The program uses integer units of $1/450$. For sizes $3+2$,
$3+1+1$, $2+2+1$, $2+1+1+1$, $1+1+1+1+1$ it visits respectively
1, 20, 20, 592, 31,201 lists. These include all realizable lists
by the preceding constraints. Only the following types can exceed
20, up to exchange of equal classes, in pair order $12,13,23$.

| Sizes | Types | Maximum excess above 20 |
|---|---|---:|
| $3,2$ | X | $.64$ |
| $3,1,1$ | DOP, DPO, DDO | $2/3$ |
| $2,2,1$ | XDX, ODD, DOP, DXX, DDO | $1$ |

In particular the block loss from 24 is at least three. Total
loss over all blocks is strictly below four by the linear charges
and the stretched heights, with a six-unit height loss if all
heights agree. Every smaller varying block loses at least $5/3$.
Thus if a four-space varies it is the only varying block, its
types are on this list, and there are ten common columns including
height. If no four-space varies the smaller-block theorem applies.

## Converting and rounding the ten common columns

Keep the listed pair type even if its actual bound could be lower.
For each pair let $b$ count its shared axes in the four-space and
$c$ be the listed extra bound. Within a class take $(b,c)=(4,0)$.
Let $m$ now be the maximum on all $9+b$ shared internal axes and
$Q$ their sum of squares. Flipping there gives
$$
 7<4D\le c+Q+4(1-m),\qquad Q>3-c+4m.
$$
Set $a=3-36/25=39/25$ and
$$
 w(t)=\frac{(a+4)t^2}{a+4t},\qquad
 p(t)=2(1-w(t)-w(1-t))=
 \frac{4a(a+2)t(1-t)}{a(a+4)+16t(1-t)}.
$$
By the parity argument, $w$ on all shared axes covers $4D-c$.
An axis shared by any group of two through five layers costs at
most $g(s)$ under $w$, losing at least $p(t)/2$ on any distinguished
pair. On the common columns the loss is at least $p(t)$.
Indeed the [circle loss proof](../../a17/cover13.md#circle-costs-and-their-loss)
uses convexity and interpolation between two antipodal pairs.
The worst within-group sum at the interpolation vertex $(0,0)$
is $0,1,2,4$ for $s=2,3,4,5$, so the losses there are $1,1,2,2$.
The same reasoning applies to our $w$.

As $10\cdot6+21-80=1$, the total loss is at most one. For each
pair, using the decrease of $p(t)/t^2$,
$$
 1\ge\sum_{\rm common\ internal}p(t)+
 \tfrac12\sum_{\rm shared\ in\ block}p(t)
 \ge (Q-bm^2/2)p(m)/m^2 .
$$
Thus $m>.9$. First $m>.5$ by $Q\le13m^2$. On $[.5,.9]$
the product $((3-c)/m^2+4/m-b/2)p(m)$ decreases and at $.9$
exceeds one for each of the listed $(b,c)$ including $(4,0)$.

Use [the common-column weight and cut lemma](../../a17/cover13.md#rounding-a-column)
with $f$ linear between tenths and values times 100 given by
$$
 0,1,4,9,16,25,36,49,69,91,100.
$$
For $\alpha=(1-m)/m$ we have on $[0,m]$
$$
 f(t)-t^2\ge\alpha\big(t^2-\tfrac32p(t)\big).
$$
Through $.7$ the bracket is nonpositive by the monotone ratio.
From $.7$ to $.9$ use $\alpha\le1/9$ and test at the three
knots, using $p(.7)>.38,p(.8)>.30,p(.9)>.19$ and concavity
between knots. Above $.9$ use $f(t)\ge t$. In the four-space
use $t$ on the $b$ shared axes, giving excess at least
$\alpha t^2$. Hence the total gain over $Q$ is at least
$\alpha(Q-3/2)\ge4(1-m)$. Use $f$ also on the height column.

By [the exact cut check](../../a17/check_cover13.py), the
ten columns can now be rounded to balanced cuts with counts
$N_e$ summing to 60. The common contribution on each edge is
at most $N_e+1/2$, since common losses still sum to at most one.
On every four vertices the sum of common contributions is at
most the corresponding sum of counts. In particular
$$
 N_e\ge
 \begin{cases}
 4 & \text{within one class},\\
 6 & \text{on D, R, P},\\
 7 & \text{on X, O}.
 \end{cases}
$$
Within a triple of equal frames, the four-space contributes
at most eight in total, so the three counts sum to at least
$24-8-3/2$ and hence at least 16 by triangle parity.

## Excluding all rows

* For $3+2$ the required total is at least $16+4+6(7)=62$.
* For $3+1+1$, type DOP requires $16+3(6)+3(7)+6=61$.
  In DPO and DDO the minimum sum is $16+6(6)+7=59$.
  The large triangle already needs 16 and its sum is even,
  so it has exactly 16. The two sets of three edges out to
  the singletons have even minima. The singleton pair could have odd count
  only if the two three-edge stars differed in parity on all
  three corresponding edges. That would require at least three
  excess units. Hence the singleton pair has even count, using
  the only excess unit. The four vertices consisting of
  the large class and the endpoint of the D comparison have
  total count 34. Their block contributes at most
  $8+2+3(11/9)<14$, contradicting demand 48 by the four-vertex
  bound.
* For $2+2+1$ type XDX already requires $2(4)+6(7)+2(6)=62$.
  In ODD the lower sum is 60, but the path through the singleton
  has even counts while its direct O edge has odd count.
  In DXX all minima are met, so the first two classes have
  total count 32. In DOP and DDO the minimum sum is 58. The
  first two classes have only even minima on their six edges,
  so all six actual counts are even too. A nontrivial parity cut
  on four vertices would need at least three excess units.
  The singleton therefore has the same count parity against
  all four vertices. Its minima comprise two even and two odd
  counts, consuming both excess units. Again the first two
  classes have total count 32. On those four vertices the block
  contributes at most $8+2+4(11/9)<16$, contradicting demand 48.

This excludes every extra case. The finite span result implies
the density bound by the same tile count as in the smaller-block
theorem, with equality attained by its aligned example.
