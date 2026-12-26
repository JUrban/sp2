# Four-dimensional stability and independent verification

I checked [the global argument](../a08/GLOBAL.md) through commit
`d6cf081`, including the geometric partition in §1 of
[the local argument](../a08/README.md). I found no gap. The following
strengthenings use the same coefficient file.

For any finite set of centers with minimum distance at least two write $V_x$
for the volume of the Voronoi cell cropped at radius $\sqrt2$, $W_x$
for the cubic count in the global argument and $T_x=\sum |f|D_f$ over
its flags, including spherical pieces. Then
$$
 \sum_x (V_x-8) \ \ge\
 \frac{181}{1000}\sum_x(24-W_x)+\frac{1}{50000}\sum_x T_x,
 \qquad |V_x-8|\le\frac35 T_x. \tag{1}
$$
In particular one can include $\sum_x |V_x-8|/30000$ as the error
term in the volume bound, or use the slightly larger coefficient
$$
 \sum_x (V_x-8) \ \ge\ \frac{5430}{29999}\sum_x (24-W_x).
 \tag{2}
$$
The sum of cropped volumes is the volume of the union of balls of
radius $\sqrt2$. All these formulas also hold per fundamental domain of
a periodic set. Equality in (2) for a nonempty periodic set forces
$\sqrt2D_4$ up to isometry. The geometric result below controls the
local error from that configuration **linearly** in $T_x$.

These statements need no bound on $W_x$. Interpreting them as
stability for occupied density near $\pi^2/16$ uses the external
$W_x\le24$ input quoted in the global argument. I did not verify that
external theorem. The equality statement for (2) is independent of it.

## Audit of the global flag argument

The interior-pivot argument works even in the presence of ties on
the cropping sphere. In particular at the endpoint of a tetrahedron
edge of the Voronoi diagram one can keep the four defining sites in
any order. Each earlier pivot lies strictly inside the cropping ball
and satisfies all omitted inequalities strictly. The open segment
from that pivot to the next face satisfies those omitted inequalities
strictly until the new tie. Thus even a multiply tied endpoint supports
the entire required group of flags. An initial spherical piece has
score per volume $1-(8+24B)/(2\pi^2)$, greater than $1/50000$.

For a three-dimensional facet reached in the first step, its projected
fraction of directions at the original center is the integral of
$h/|y|^4$ over the facet divided by $2\pi^2$, with $h$ the facet height.
Dividing by the four-volume multiplies the facet average by $4/h$.
The analogous transverse integral uses the radial extent to power
$-3$ and multiplier $3/(4\pi)$ on each ray. These yield exactly the two
terms of $K$. At the regular flag the mean direction fraction per
volume is $1/8$ and the mean weighted transverse fraction per volume
is $3$, by the reference cell in the global proof.

I checked the reciprocal estimate. With $z^2=x(x-y)$ and $a=2-x$,
$4x-4-xy=z^2-a^2\ge0$. This gives the identity before the estimate,
and $x-y+ap_j=2(1-u)/j$ makes the direction of the estimate correct.
For (3) of the global argument the lower bound on $L_n$ yields the mean
$a(n-2)U_S-a(n-2)(U_S-\kappa_n)-(n-2)a\kappa_n=0$.
The multiplier at each stage is constant on the choices still being
averaged. At the tetrahedral stopping case $L_5(2,c)=2t^3$.

### Independent arithmetic

Run from the root with NumPy and SymPy.

    venv/bin/python -B sprint/a49/angular.py
    venv/bin/python -B sprint/a49/star.py

[The angular check](angular.py) uses only
[the JSON coefficients](../a08/certificate.json) as input from a08.
It proves the global certificate with $\eta=1/50000$, twenty times the
printed margin. [Log](angular.log). The original checker also passed
with its original margin. The alternative check uses the following
details.

* The same Machin identity for $\pi$ uses 19 and 20 terms in each
  arctangent. For the derivative of $-J$ take 20 terms instead of 16.
  The absolute tail for the integrated derivative is at most
  $32\binom{22}{2}/(5\cdot27\cdot3^{20})$ by the geometric majorant.
  Positivity of the lower enclosure is checked before rescaling by
  $6A/\pi^2$. Both radial inequalities use the same rational envelopes
  as in a08 and the endpoints of the new $\pi$ interval.
* All polynomial integrations use
  $\int_0^1 v^{2i}(1-v^2)^j\,dv=2^j j!/\prod_{\ell=0}^j(2i+2\ell+1)$.
  The score subtracts the average at $s=m=t=r=0$ before the error budget.
  The three face slacks come from multiplying $4x-4-xy$ by $3/2,3,5$.
  The check enforces the missing variables of the first three multipliers.
* To get Bernstein coefficients, homogenize each $x^j$ by multiplying
  by $(x+y)^{n-j}$ in degree $n$, then divide each term of index $i$
  by $\binom ni$. After exact conversion, scale all coefficients by
  one positive factor so their magnitudes are at most $2^{61}$ and
  round down. Subdivide by the de Casteljau recurrence with every
  pair average rounded down. These remain lower bounds and every sum
  fits in a signed 64-bit integer. Nonnegativity of the rounded arrays
  therefore proves the original signs.

## Local volume estimate

Let $p$ be the direction fraction per volume in a flag, so
$p=(6/\pi^2)\mathbb E J(s,q)$ on a facet. Put
$$
 q_0=1/3+u^2/6+u^2v^2/2,\qquad
 q-q_0=\tfrac23m(1-u^2)+\tfrac12t u^2(1-v^2)-\tfrac25r u^2v^2.
$$
Here $u^2,v$ are independent uniform variables on $[0,1]$.
For $1-8p$ use the tangent bound for the convex integrand at
$s=0,q=q_0$. Drop the contribution from $r$ and use $q_0\ge1/3$.
With
$$
 H_j=\frac{48}{\pi^2}\int_0^1\frac{2z^j}{(1+z^2/3)^3}\,dz
$$
this gives
$$
 1-8p\le (H_2-H_4)s+H_4(m/3+t/6)
 \le (91s+37m+19t)/100.
$$
Indeed replace $(1+w)^{-3}$ by its degree-four Taylor polynomial
at zero, an upper bound by the fifth derivative, and use $\pi>3.14$.
For $H_2-H_4$ apply this replacement to the difference integrand.
[Arithmetic](star.py). Since $m\ge2s/3$ and $t\ge3m/4$, this last
quantity is strictly below $0.6D_f$ for $D_f=s+m+t+r>0$.
In the reverse direction $8p-1\le(48/\pi^2)(2/5)r/15$ by dropping
the nonnegative shifts and bounding the derivative on the segment
between the actual and reference arguments. Both arguments of
the inverse square are at least one. On an initial spherical piece
$|1-8p|=1-4/\pi^2<0.6$. Summing with weights $|f|$ proves the second
part of (1), strictly if $T_x>0$. Now
$\sum T_x\ge(5/3)\sum(V_x-8)$ proves (2). For a periodic set apply
the finite result on a growing union of periods. The boundary layer
is negligible since the neighborhood radius is fixed and each term is
uniformly bounded.

## Linear stability of the root star

Write $R=\{\sqrt2(\pm e_i\pm e_j): i<j\}$. Define $d_x$ by minimizing
$\max_{r\in R}|y_r-x-Or|$ over all orthogonal maps $O$ and assignments
to distinct other centers $y_r$, and truncating at one. Use one if
no assignment exists. There is an absolute finite constant $C$ with
$$
 d_x\le C T_x. \tag{3}
$$
The proof is non-effective. Thus (1) controls the total discrepancy of
the stars with a positive coefficient. For example, with the extra
input $W_x\le24$, the fraction of centers of a periodic packing with
$d_x>\epsilon$ is at most $50000 C(\overline V-8)/\epsilon$.

**Compactness.** Suppose $T_x\to0$, fixing the origin as center.
Keep the other centers of distance at most $2\sqrt2$. Their number
is uniformly bounded by disjoint unit balls in a bounded ball. On a
subsequence they have fixed cardinality and converge as labeled points.
We claim that the limiting cropped cell has only regular flags.

Any exposed spherical patch of positive measure at the initial step,
or in a face with two or three defining sites, contains a relatively
open piece with strict slack to all other sites. Indeed each extra tie
on that sphere is lower-dimensional since the corresponding face pivot
has strict slack. The earlier pivots and these patches persist under
perturbation, by independence and strict inequalities. More explicitly
one can choose a compact angular subpatch with positive measure in the
face, identify nearby face directions with it by orthonormal frames,
and use continuity of the pivot and sphere radius there. All coning
heights stay positive. Such a branch has $D_f\ge1$ and is impossible.
An interior vertex persists by independence of the five tied sites,
and would have $r>0$ and positive flag volume. It too is impossible.

It remains to consider a branch reaching a one-dimensional face and
then the sphere. Its pivots up to the tetrahedral pivot are strict as
above. On the ray from this pivot in the face, the endpoint distance
is continuous under perturbation. It is the minimum of the distance
to the sphere and the positive half-space exit distances. A denominator
tending to zero in an exit formula gives an unbounded exit distance
because the pivot slack stays positive. Thus even a multiple tie at
the endpoint gives a converging branch with volume bounded below,
whether it ends on the sphere or just inside. We get $s=m=t=r=0$
for every such limiting flag.

**Identification.** The limiting half-space intersection lies in
the ball. Otherwise a segment from zero to a point outside the ball
would give a strictly exposed spherical patch. It is a polytope.
Its vertices are on the sphere. The relative interior of each
positive-dimensional face meets the open ball, by strict convexity.
Every complete flag in the coning subdivision therefore has successive
squared radii $1,4/3,3/2,2$ and orthogonal increments. This subdivision
is face-to-face, since each common face has the same pivot in both
subdivisions.

Align one chamber with a chamber of the reference cell of $\sqrt2D_4$.
Every internal wall omits exactly one of the four nonzero vertices.
The adjoining chamber retains the other three at the same ranks.
Their squared radii and pairwise inner products are fixed, since the
inner product of two pivots is the earlier squared radius. Consequently
the missing vertex has exactly two possible positions, symmetric across
the wall's span, and adjacency selects the opposite one. This argument
applies on both complexes. All chambers are reached across internal
walls, as can be seen by paths avoiding the codimension-two skeleton.
So the two complexes coincide. The 24 facet pivots determine the 24
centers at twice their positions. This proves $d_x\to0$ along the
subsequence and hence for any sequence with $T_x\to0$.

**First-order estimate.** At a neighbor $y$ with midpoint $p=y/2$
and $|p|\le1.1$, every other site besides zero and $y$ has distance
at least $\sqrt{4-|p|^2}$ from $p$. Thus the three-ball of radius $1/4$
at $p$ in its bisector lies in the cropped facet. The cone from zero
has volume at least $\pi/192$. As $D_f\ge s$ on this entire cone,
$|y|^2-4\le(768/\pi) T_x$.

If (3) failed there would be a sequence with $0<d_x\to0$ and
$T_x=o(d_x)$. Rotate each optimal match to write its assigned centers
as $r+d_x v_r$ for $r\in R$, passing to a limit of the $v_r$ with
maximum norm one. The preceding radial bound implies $r\cdot v_r=0$
for the limiting vectors. For $r\cdot s=2$, separation gives
$s\cdot v_r+r\cdot v_s\le0$. These inequalities all vanish, since
the sum of the eight adjacent roots of $r$ is $4r$. The resulting
linear system has rank 90 in 96 variables, as checked by exact
elimination in [star.py](star.py) after dividing all roots by $\sqrt2$.
The six-dimensional space of skew-symmetric rotations supplies the
entire kernel. Thus $v_r=Lr$ for a skew matrix $L$. Replacing the
alignment by $\exp(d_x L)$ gives an error $o(d_x)$, a contradiction.

**Periodic equality.** Equality in (2) forces every $T_x=0$ by strictness
in the volume estimate. Each star is therefore exact and, by the
identification above applied to the constant sequence, has only its
24 contacts at distances below $2\sqrt2$. Align one star with $R$.
At its neighbor $r$, the vector $-r$ and all eight adjacent roots
are known from the original star. They uniquely determine the rest.
In the model, for a given root the six perpendicular roots are exactly
the differences of pairs of its eight adjacent roots whose difference
has length two. This follows by taking the given root to be
$\sqrt2(e_1+e_2)$. Negatives supply the remaining roots. Hence the
same orientation propagates to all centers generated by $R$, which
span $\sqrt2D_4$ over the integers. There is no room for any additional
center since its covering radius is $\sqrt2$. The reference packing
attains equality.
