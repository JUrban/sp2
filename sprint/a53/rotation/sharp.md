# An explicit improvement of the short-pair threshold

The [exact short-pair condition](README.md) suffices with $5/4$
replaced by **$1.2499$**. The proof also works abstractly with
the [metric labels](metric.md) and distinguished pairs of opposite
classes, with distance seven exactly for opposites. Use their exact
separation bounds except on a set of unordered class pairs called
weak, invariant under either opposite and all of distance three
or four. On a weak pair impose only the squared planar separation
$1.2499$. The conclusion is the finite planar inequality with
$R=1/\sqrt2$. For the layer theorem use incompatible pairs as weak.

## Negative critical triangles

Keep every selected cut with $K\le3$, including those on weak
pairs. Use [the perturbation ledger](../binary/ledger.md) with
[the metric tests](metric.md) and uniform error $z=.0001$.
Only distance-three weak pairs can lose anything on a lower square.
In particular no new single-class interior corners are possible.
For the explicit margins apply [the enlarged angular tests](../../a60/effective.md#1-angular-checks)
with $z_0$ replaced throughout §1 by $z$. The
[replay](sharp.py) performs this substitution in
[robust.py](../../a60/robust.py), running its angular, corner
and block routines. See [the log](sharp.log).

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 15 venv/bin/python -B sprint/a53/rotation/sharp.py
```

All ten ordered negative signatures and 928 ordered fourth-class
tuples before merging equal tests are included. The changes concern
only strict checks. Short-side squares are still in $[1,5/4)$
and the radius and right-angle estimates there are unchanged.
All mixed triangles are acute since the base has square at least
one and both other sides have square at least $1.2499$, with each
square below two. A selected leg in a critical triangle still has
class distance three since lesser positive distances require square
at least $1.5$. The strict angular checks and the unchanged exact
cases therefore imply multiplicity at most two and (3) of the
ledger. No estimates from the later sections on diagonal deletion
or pairing are used.

Writing $m$ for the multiplicity of the retained pieces,
$V=\bigcup_{p\in F}B(p,R)$, and $d_U=\operatorname{area}(U)-1/2$
for each grouped critical triangle, we obtain
$$
 2|V|-\#F\ \ge\ \int_V(2-m) -
    \sum_{U:d_U<0}|d_U|,\qquad 0\le m\le2\quad\text{a.e.}
$$
In this formula $|V|$ denotes planar area.

Every $U$ counted in the sum has a weak pair from its base class
to the apex class. Indeed its squared sides $X,Y,L$ lie between
$(1,1.2499,1.2499)$ and $(1.02,1.28,1.28)$ respectively. On this
acute box all three area derivatives exceed $.1$, as checked by
the corner routine. The minimum area is $\sqrt{.9999}/2$.
Hence $|d_U|<.0000251$, and
$$
 X-1+Y-1.2499+L-1.2499 < .000251.
$$
Write $A$ for the common class of the base ends and $C$ for the
apex class. We have $K(A,C)=3$. Center at the actual base midpoint
with the base horizontal and apex above. The two base ends differ
by less than $.000063$ from $a=(-1/2,0),b=(1/2,0)$ respectively.
The apex differs by less than $.0002$ from $c=(0,1)$, since its
horizontal coordinate $u$ satisfies
$|u|=|Y-L|/(2\sqrt X)<.000126$ and the squared height
$(Y+L)/2-X/4-u^2$ lies in $(.99983,1.00003)$.

## A disk of missed second coverage

Set $Z=(0,.595)$, $r=.004$. Every point of $B(Z,r)$ is within
$.41$ of the actual apex. No distinct site selected against it
can be closer, since selected sites are separated by at least one.
Thus none of them can retain any such point. We show that **no
unselected neighbor is even within $R$ of a point in this disk**.

Otherwise reflect as necessary and write the neighbor as $q=(x,y)$,
$x\ge0$, with $|q-Z|<.711107$. Put $k=K(q,A),l=K(q,C)$.
Then $l\ge4, k\ge1, k+l\le11$ by selection and the perimeter
bound. Put $W=x^2+y^2$. The radius test and the distances to the
base and apex imply
$$
 W\le .15165+1.19y,\qquad W\ge 1.75-k/4+x-.0003,
 \qquad W\ge 1-l/4+2y-.0006.
$$
Indeed $|q-b|<1.49$ and $|q-c|<1.117$. Replacing the actual
positions by $b,c$ can cost at most $.0002,.0005$ respectively
on squared distances. Add $.0001$ for any weak bound.
We exhaust all possibilities, using that weakness of $A,C$
also passes to either opposite.

* If $k=7$, the class of $q$ is opposite to $A$. Its squared
  gap to the actual apex must be at least $1.2499$. But
  $(.711107+.405+.0002)^2<1.2499$.
* If $l=7$, the class of $q$ is opposite to $C$. Its squared
  gap to the right base vertex is at least $1.2499$. Hence
  $W\ge1+x-.0003$. The displayed inequalities give
  $$0<y\le (.7506+.15165)/.81<1.114,\qquad x<.479.$$
  Thus $y^2\ge .9997+x-x^2\ge .9997$. But then
  $x^2+(y-1)^2<.479^2+.114^2<.2494$, impossible.
* Otherwise increase the two indices as needed to $(6,5)$
  or $(5,6)$, relaxing the inequalities. In the first case
  $.09805+x\le1.19y$, $y\le(.2506+.15165)/.81<.497$,
  so $x<.494$. This gives
  $(x-1/2)^2+y^2\le1/4+.497^2<.4997$, impossible.
* In the second case $.29+x/1.19\le y<.806$ and $x<.62$.
  If $x\le.2$, then $y^2\ge.4997+x-x^2\ge.4997$,
  giving $x^2+(y-1)^2\le .2^2+.3^2<.4994$.
  Otherwise $x^2+(y-1)^2\le x^2+(.71-x/1.19)^2<.4994$
  by convexity on $[.2,.62]$. Both are impossible.

Thus throughout the disk the unique nearest site is the apex
and $m\le1$ off boundaries.

## Summation

The disks for negative critical triangles have disjoint interiors.
Indeed overlap would force the same unique nearest apex. At that
apex each disk lies strictly inside the angle of its own triangle.
To see this, its displacement from the apex has horizontal
component below $.005$ in magnitude and downward component
above $.4$. The two base directions have opposite horizontal
components above $.49$ in magnitude and downward components
below $1.01$. The corresponding angular gaps at this apex for
distinct grouped triangles are disjoint by the original grouping.

Consequently $\int_V(2-m)$ is at least $\pi r^2>.000048$ times
the number of negative critical triangles. This absorbs every
negative part with room to spare, proving the theorem.
