# Removing all pure blocks of type 2,2,1

**Theorem.** In [the mixed theorem](mixed.md) also permit arbitrary
four-spaces of type HHH on sizes $2,2,1$. One may further permit
a single block of type H or HHH with a class of size three if it
is then the only other varying block, by
[the three-layer-frame argument](../../a17/rotation/block.md).
As usual first replace lone outliers and split off all axes common
to the five occurrences.

Thus after this extension any unresolved configuration must
have a pure H or HHH four-space with a class of size three **and**
another varying block other than pure HHH on $2,2,1$.
See [the primary block argument](primary.md) for such combinations.

## Four binary columns

Call each pure HHH four-space on $2,2,1$ a supplement. Use the
[antipodal words](../../a17/rotation/mixed.md)
$$
 (0000,1111),\qquad (0011,1100),\qquad (0101)
$$
for its three classes. The four binary columns are balanced cuts.
Their total charge on a pair is four within a class and two across
classes. We will count them among the common columns. Their
preliminary and final charges, rounded counts and all their losses
are exactly those of binary columns. This replaces upper bounds in
a proof, without changing any actual shifts.

Start with the linear reduction of [the mixed theorem](mixed.md).
On a pair in the same frame on one supplement, that block can
pay for parity by itself. Indeed if its largest residual is $r$,
its rounded squared norm including parity is at most
$4r^2+4(1-r)\le4$. On a pair in distinct frames in at least
two supplements the parity saving for two H comparisons covers
the full correction, also if lifting further H blocks in either
of their own frames. More explicitly each of the two nearer
lifts costs at most $2m_*$ where $m_*$ is the maximum residual
on these two blocks. Pay $4(1-m_*)$ on them together.
In both situations all unsupplemented coordinates need only
their squared charges before parity. These are covered by every
scalar profile used below.

The initial linear argument is unchanged when there is just
one supplement and the pair is in different frames there.
So the reductions by total loss to possible configurations
of the other blocks apply unchanged. After this reduction the
only case requiring a new scalar argument is **exactly one**
supplement and a pair crossing its partition. Even here, if
another block on the pair receives a fixed charge two for an H
comparison we can use the two-block parity saving just proved.

## Scalar bounds when exactly one supplement differs

Let $I$ be the remaining common internal axes, of size $N$, and
$J$ the other shared axes of this pair, of size $b$. On these
write $Q=\sum t^2$ and $m=\max t$. Let $c$ bound the remaining
nonshared charges outside the supplement. Use
$$
 7<4D\le2+c+Q+\min\{2(1-m),4(1-m)^2\}. \tag{1}
$$
This follows by the [linear](mixed.md) and
[quadratic](../../a17/rotation/mixed.md) estimates for the H
comparison. One can first fix residual grid choices on the
other varying blocks. A shared axis suffices for simultaneous
correction of the two site parities after any single parity
flip. A shared axis exists on every pair and in this case
lies outside the supplement.

For the three-layer-frame argument on an additional pure
four-space, include the four coordinates of **any prescribed
lift** in $I$, using either frame of that pair, taking
$(N,b,c)=(9,0,0)$. A flip along any of those four coordinates
is possible by changing an integer translation on its own
site while fixing the other site there. It preserves any
required lift modulo two in the chosen frame. Thus (1) is
valid for each such choice. The exception of edge $34$ with
different frames in the final charges of that argument can
simply be charged two by the two-block saving, hence also four.

Use $W_d(t)=(d+4)t^2/(d+4t)$ and
$p_d(t)=2(1-W_d(t)-W_d(1-t))$. The preliminary charges on $I,J$
are $W_{d'}$ with
$$
 d\le d'\le 2(3-c)
$$
on the rows below. Thus they pay the linear term in (1),
since $4Q/(d'+4m)\ge2$ by $Q>3-c+2m$. In this statement
for $c$ we use the indicated upper bound, except that in
the exceptional single three-space we retain the actual
mixed cost outside (1) when summing. The argument still
pays exactly that cost plus the profile, since (1) also
holds with the actual cost and $Q>3-c+2m$ follows using the
upper bound. All earlier losses apply as stated, because
the supplemented columns lose zero. In particular with $p=p_d$
$$
 \sum_I p(t)+\tfrac12\sum_J p(t)\le C. \tag{2}
$$
Indeed $p_d$ is increasing in $d$ by the formulas. For the
additional pure four-space this uses the full
[loss argument](../../a17/rotation/block.md#distance-charges-and-loss)
on the prescribed frame of each edge, using $W_3$ on each lift
and taking the minimum. The available surplus for the successive
common profiles is then unchanged.

Here is the list of uses of (1). The linked proofs specify $f$
on $I$ including their successive profile choices. Put
$T_g(t)=t^2+gt(1-t)$ on $J$, with $g=1$ unless indicated.
Use $D_0=11/9$, $X=36/25$, $P=2/5$, $O=4/3$, $a=39/25$.
The table entries give the applicable upper bounds even for
smaller actual costs.

| Remaining case | $N$ | $(b,c)$ | $d$ | $C$ |
|---|---:|---|---:|---:|
| [Parallel](../../a17/line14.md) | 9 | $(0,0)$ | 3 | $4,3.8,3.67,3.5$ |
| [Pure four-space with triple](../../a17/rotation/block.md) | 9 | $(0,0)$ | 3 | $4,3.8,3.5$ |
| [Three-space with three classes](../three/README.md) | 6 | $(3,0),(1,P),(0,D_0)$ | $a$ | 1 |
| [Exceptional three-space](../../a17/three/scalar.md), $g=1/2$ | 6 | $(3,0),(0,D_0)$ | $16/9$ | $7/3$ |
| [Non-H four-space](README.md) | 5 | $(4,0),(2,P),(1,D_0),(0,X)$ | $a$ | 1 |
| [Mixed four-space](mixed.md) | 5 | $(4,0),(2,P),(1,D_0),(0,X)$ | $a$ | $19/9,14/9$ |
| [Two mixed four-spaces](double.md) | 1 | $F+F$ | $1/3$ | $2/9$ |
| [Mixed four-space plus triple](double.md) | 2 | $F+T$ | $4/9$ | $4/9$ |
| [Two exceptional triples](../../lead/line/double.md) | 3 | $T+T$ | $5/9$ | $2/3$ |

In the last rows add pairs of entries from
$$
 F=\{(4,0),(1,D_0),(0,O)\},\qquad T=\{(3,0),(0,D_0)\}.
$$
For the three-space with three classes we increase final charges
on $J$ from $W_{16/9}$ to $t$, retaining all the aggregate bounds
by the semicircle cut. The [single plane](../../lead/line/README.md)
uses only preliminary charges $W_{13/5}$ with $c\le P$, so needs
no table row.

## Rational check and conclusion

For each table row we have
$$
 \sum_I(f(t)-t^2)+g\sum_J t(1-t)\ge4(1-m)^2.
$$
Here are the details of [the check](supplement.py).
The inequality $(N+b)m^2\ge Q>3-c+2m$ excludes $m\le1/2$
by convexity and the endpoint tests. For $m\ge.95$ the largest
coordinate suffices since $f(m)\ge m$ and $g\ge1/2$.
Otherwise take a slab $[l,u]$ of width $.001$, and put
$G=4(1-l)^2,R=5-c-G$. Thus $Q>R$. If $(N+b)u^2\le R$
the slab is impossible. By (2) and monotonicity of $p(t)/t^2$,
we can also discard it if
$$
 \max(R/2,R-bu^2/2)p(u)>Cu^2 .
$$
If the largest coordinate suffices at both endpoints for
both choices of its profile, it suffices throughout by concavity
of the differences on the slab.

In each remaining slab use the two multipliers of
[the mixed scalar argument](mixed.md#the-ten-common-columns).
For $h=0,b$ put
$$
 r=R-hu^2,\qquad e=C-hp(u)/2,\qquad y=G-hgu(1-u).
$$
Find $\alpha,\beta\ge0$ with $\alpha r-\beta e\ge y$ for
both triples, and with
$$
 f(t)-(1+\alpha)t^2+\beta p(t)\ge0\qquad(0\le t\le u).
$$
All $e$ here are positive. Take $\beta$ as the smaller of
the two bounds, and intersect the linear conditions on $\alpha$
at the knots through $u$ and at $u$ including nonnegativity
of the bounds. Concavity between knots gives the displayed
comparison. On $J$, $T_g(t)-(1+\alpha)t^2+\beta p(t)/2$
is concave and minimized at zero or $u$. Summing gives the
required gain by the two triple tests and (2).

This supplies the final charge on each edge, leaving only
column rounding and counting in the cited proofs. The four
columns supplied by each supplement are already balanced,
and height remains an ordinary common column. Thus those
arguments apply without changes, proving the theorem.
The new rational check is included in
`sh sprint/a53/four/replay.sh` from repository root.
