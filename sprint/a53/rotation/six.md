# Six projected slots force a mixed or square configuration

Take arbitrary full $D_7$ layers in minimum separation $\sqrt2$,
over sites $A,B,C,E,F,G$ near the six positions
$$
 A_0=(-1/2,0),\quad E_0=(0,0),\quad B_0=(1/2,0),
 \qquad F_0=(-1/2,1),\quad C_0=(0,1),\quad G_0=(1/2,1).
$$
Normalize the projected positions as in the
[paired area estimate](../../lead/layers/pair.md).
The following dichotomy has **no internal grid, orientation, or label
hypotheses**. For all sufficiently small maximum planar position
errors $t$, in the frame and origin of $A$ the translation lattices
are on the exact half-grid, with all internal shifts uniformly close
to it as $t\to0$. Moreover there are absolute constants $c,\rho>0$
such that for $t<\rho$ one of the following holds.

* The internal squared minimum between $A,C$ is below one and
  $[ABC]+[EFG]\ge1+c\epsilon$, with $\epsilon$ the maximum of
  $t$ and the six norms of the internal shift errors from the grid.
* The internal squared minimum between $A,C$ exceeds $3/2$.
  The two rows have identical translation lattices and their
  rounded classes and parities are as in a pair of square grids.
  The triangle-area inequality can fail in this alternative.

Thus the mixed case of the six-site estimate needs just the six
projected slots and a **single** non-square comparison. The new
ingredient is that the horizontal contacts force enough internal
discreteness for a two-case argument.

## Horizontal contacts

Consider any sequence with $t\to0$. Use the frame of $A$ and set
its origin to zero. A layer over a site at planar distance tending
to $1/2$ from $A$ has all its points uniformly approaching
$\mathbf1/2+\mathbb Z^7$. Indeed for the maximum coordinate
residue $m\in[0,1/2]$ modulo integers, rounding with parity gives
internal squared distance at most
$$
 \sum_i x_i^2+1-2m\le 7m^2+1-2m\le7/4,
$$
where $x_i$ are the absolute coordinate residues. Equality requires
$m=1/2$ and all seven residues $1/2$. Compactness and the packing
constraint give the uniform assertion. The same holds in the other
site's frame with the sites reversed.

Hence all translations of the approaching layer have small residues
modulo integers. Taking all multiples shows they are integral for
every late term. An orthogonal $U$ carrying $D_7$ into $\mathbb Z^7$
is a signed permutation. Its rows have norm one and belong to
$D_7^*=\mathbb Z^7\cup(\mathbf1/2+\mathbb Z^7)$, so they are
integral. Thus both sites share their cube frame.

Apply this on $AE,EB$ and separately on $FC,CG$. On each row
we now have the same translation lattice, shifts uniformly close to
a half-grid in that row's frame, and the two endpoints have the
same rounded cube class. Their rounded parities are opposite since
a coincidence would give vanishing internal distance and planar
distance tending to one. In particular $A,B$ approach the two
parities of $\mathbb Z^7$, while $E$ approaches one parity of
$\mathbf1/2+\mathbb Z^7$.

## Forcing the other row onto the first grid

For any point of the actual layer $C$ let $x_i\in[0,1/2]$ be
its absolute residues in $A$'s frame. Define
$$
 Q=\sum_i x_i^2,\quad Q'=\sum_i(1/2-x_i)^2,\quad
 l=\min_i x_i,\quad m=\max_i x_i,\quad M=m+l.
$$
Uniformly over these points $Q\ge3/4-o(1)$ from $AC,BC$, because
the two rounded base parities cover the integer lattice. From $EC$,
$Q'+2l\ge1-o(1)$ since rounding to the specified parity against
the all-half vector costs at most $2l$ extra. The small errors
in both comparisons are uniform since translating a lattice changes
distance by at most the translation norm.

In any limit of residues, $x_i^2\le M x_i-ml$ implies
$$
 (1-M)\cdot3/4+M(1-2l)\le(1-M)Q+MQ'\le7M/4-7ml.
$$
Consequently
$$
 0\le \tfrac32(m-1/2)+l(\tfrac32-5m+2l).
$$
The right hand side is strictly convex in $l\in[0,m]$, with endpoint
values $\tfrac32(m-1/2)$ and $-3(m-1/2)^2$. Thus $m=1/2$ and
$l=0$ or $1/2$. All inequalities are equalities. If $l=0$,
equality in the coordinate inequalities and $Q=3/4$ give exactly
three halves and four zeroes. If $l=1/2$ all entries are halves.

This proves uniform proximity of every point of $C$ to the first
half-grid, with three or seven half-odd rounded coordinates.
Again by taking multiples the translation lattice of $C$ is exactly
on that grid for late terms. Its frame matrix $V$ relative to $A$
has half-integral entries by [the row argument](../../lead/layers/rotation.md).
Since $V\mathbf1$ is integral and $V$ is half-integral, the
opposite class in the upper row also lies on the first half-grid
after rounding. More explicitly take one rounded origin for $C$,
then add the rounded relative shifts to $F,G$ in frame $V$.
The resulting shifts are within $o(1)$ of their actual origins
and belong to the first half-grid. There are finitely many relative
frames and parities and rounded shifts modulo translations, so
pass to constant data. Write $u_i$ for the resulting internal
translation errors, with $u_A=0$.

## The two limiting configurations

If some rounded point of $C$ has just three halves, say on $J$,
its internal minimum square against $A$ tends to $3/4$ by
rounding, since both parities are available by toggling a half.
Then the [two-frame velocity proof](../../lead/layers/full.md#paired-triangles-in-two-frames)
applies. Indeed its only use of $K(A,C)=3$ was to produce this
point. The common-grid identity there gives points with four halves
on $J^c$ in both $F$ and $G$. Within each row all estimates are
in its own frame. Hence this case gives the claimed strict linear
estimate with $\epsilon=\max(t,\max_i\|u_i\|)$.

Otherwise all rounded points of $C$ have seven halves, so its
translation lattice lies in $\mathbb Z^7$. Thus $V$ is a signed
permutation and the entire arrangement is in a single cube frame.
The classes of $A,B,F,G$ coincide and those of $E,C$ are their
opposite. The rounded parities on each of $AF,BG,EC$ must be
opposite since these are projected unit-length edges in the limit.
The diagonals $AG,BF$ therefore have like parities.

The squared internal minimum between $A,C$ tends to $7/4$.
This proves the asserted uniform dichotomy by contradiction
along sequences, since the finite set of possible rounded data
admits uniform constants in the first case.

## Why the square alternative is needed

Take all frames standard. Use opposite integer parities on $A,B$,
and use their reversed parities at $F,G$. At $E,C$ take the two
parities of the all-half class. Leave the four outer endpoints at
their reference positions and for $0<s<.1$ put
$$
 E=(0,s),\qquad C=(s^2/2,s+\sqrt{1-s^4/4}).
$$
The endpoints satisfy every mutual gap, and $EC$ has length one.
Every gap from a middle site to an endpoint need only have length
at least $1/2$. For the two distances most at risk,
$C_y-1\ge s-s^4/4$ yields
$$
 \min(|CF|^2,|CG|^2)\ge (1/2-s^2/2)^2+(s-s^4/4)^2>1/4 .
$$
Thus the six layers form a packing. However
$$
 [ABC]+[EFG]=\tfrac12(1+\sqrt{1-s^4/4})<1 .
$$
The area sum therefore distinguishes the mixed configuration from
nearby positions of the square arrangement. The latter positions
do not represent critical triangle pairs in the metric assignment.
