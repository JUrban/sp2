# The four-dimensional block with a three-layer frame

Keep the notation and hypotheses of [the complementary-lift estimate](mixed.md). Suppose three layers $0,1,2$ have frame $A$ in the varying block and both other layers $3,4$ have different frames from $A$. They may differ also from each other. There are nine common internal axes and one common height column.

## Distance charges and loss

Write
$$
 w(t)=\frac{7t^2}{3+4t},\qquad
 \psi(t)=2(1-w(t)-w(1-t)).
$$
The ten common columns cost $w$ at their doubled circular distances. In the block itself use these charges.

* Within a frame charge the sum of $w$ in that frame.
* Across frames use either frame of the pair and either complementary lift. Charge the **minimum** of the resulting four sums of $w$.

These give upper bounds on $4D+v^2$ as follows. In either frame of the pair fix a site of the opposite layer. In the mixed case we can realize either lift by a suitable choice of this site, using a common axis for its parity. All nine common internal residuals are unchanged. The thirteen-coordinate rounding and parity estimate of [the parallel proof](../line14.md#1-five-layers-and-one-extra-coordinate) now applies, since $4D>7$. Adding $w(v)\ge v^2$ gives the assertion.

For an edge $e$ and frame $F$ let $P_F(e)$ be the sum of $\psi$ on the four circular residuals of its doubled shift difference in that frame. This makes sense even when neither layer uses $F$. It is a pseudometric on the labels, since $\psi$ extends periodically modulo one and is symmetric, concave on $[0,1]$ and zero at its ends. For example subadditivity when the sum of two fractional parts is at most one follows by comparison to the chord from zero, and otherwise by reflection.

The total block loss $L$ is the sum of the following nonnegative losses.

1. For the $A$ triangle subtract its charge from eight to get $L_A$. In each axis the perimeter is at most two and $w(t)\le t$. For a distinguished edge of length $t$ the other two cost at most $1+w(1-t)$ by convexity and the perimeter bound. Thus $L_A\ge P_A(e)/2$ on any triangle edge.
2. On the six edges $ij$ with $i\le2<j$ subtract the charge from two to get $l_{ij}$. Averaging complementary lifts gives $l_{ij}\ge P_F(ij)/4$ for either frame of the pair.
3. On $34$ subtract the charge from four to get $L_B$. If the frames differ, $L_B\ge2$ by the same averaging. Otherwise write $B$ for their common frame. Then $L_B\ge P_B(34)/2$ immediately.

In all cases $L_B\ge P_A(34)/4$. For different frames this follows from $\psi\le3/5$. For a common $B$, let $r_i=1-t_i$ with $t_i$ the four $B$ residuals. The doubled difference in $B$ coordinates is an odd-integer vector plus errors of absolute sizes $r_i$. Its odd-integer part transforms by a half-sign matrix into an integer vector. Hence
$$
 P_A(34)\le4\sum_i\psi(r_i/2)\le4\sum_i(1-w(1-r_i))=4L_B.
$$
The second step follows by subtraction. For $r\in[0,1]$ the difference $1-w(1-r)-\psi(r/2)$ equals
$$
 \frac{r^2(158-156r+28r^2)}{(7-4r)(21+8r-4r^2)}.
$$

These bounds imply $P_A(e)\le L$ for each triangle edge and each of the six mixed edges joining the triangle to $3,4$. For an edge in the triangle use $L_A$ and, through each of $3,4$, two mixed losses paying a quarter of its $P_A$. For a mixed edge $ij$ use its own loss for a quarter and the three paths of length two for a quarter each. For the two paths via the other triangle vertices, $L_A$ pays one quarter of each required $P_A$ within the triangle. For the path via the other outside vertex use the bound for $L_B$. When $3,4$ share frame $B$, the three paths through $0,1,2$ along with $L_B$ similarly give $P_B(34)\le L$.

Let $L_h=6-\sum_e w(t_{eh})$ on the ten common columns $h$. Then
$$
 \sum_h L_h+L\le10\cdot6+24-80=4,\qquad
 L_h\ge\max_e\psi(t_{eh})
$$
by the [circle loss lemma](../cover13.md#circle-costs-and-their-loss). Therefore, for each comparison just covered, in its stated frame, the thirteen internal $\psi$ costs sum to at most
$$
 C=4-\max_h\left(L_h-\max_e\psi(t_{eh})\right).
$$
This works for either lift in the $A$ coordinates of a mixed edge, since $\psi(t)=\psi(1-t)$.

## Final cost functions

Use three profiles in order. The common-axis function $f$ is piecewise linear at $k/20$, with knot values $t^2$ through $k=12$. The following table gives the last eight values multiplied by 10000. Use the indicated upper bound $C_*$ on $C$ in the [scalar proof](../line14.md#2-four-scalar-bounds), with the same slab argument and the listed $m_0$.

| $C_*$ | $m_0$ | Tail | Block profile | Exception threshold |
|---:|---:|---|---:|---:|
|4|.797|4260, 5000, 5950, 7300, 8200, 8950, 9500, 10000|0|.20|
|3.8|.807|4260, 5000, 5850, 7210, 8200, 8950, 9500, 10000|0|.50|
|3.5|.822|4260, 4950, 5850, 6975, 8250, 8900, 9500, 10000|3|none|

The function $F$ in the block uses the first row for profile 0. For profile 3 it uses the last row with 5850 increased to 5890 and 6975 increased to 7000. Thus $F\ge f$. The scalar argument, checked with fractions, implies
$$
 4D_e+v_e^2\le b_e+\sum_h f(t_{eh}),
$$
where $b_e$ is as follows.

* Within the triangle $b_e$ is the sum of $F$ in the $A$ axes.
* On a mixed edge to $3$ or $4$ it is the smaller sum of $F$ over the two complementary lifts in $A$.
* On $34$ use $b_e=4$. For a common frame this follows as above since $F\le1$. If they differ, the complementary-lift bound gives $4D\le Q+2+4(1-m)^2<Q+4$ with $m>.7$ as in [mixed.md](mixed.md).

The simultaneous rounding test in [the finite proof](finite.md) gives one balanced cut per common column dominating the weighted $f$ costs for all the weights of that profile. An exception certifies $L_h-\max_e\psi(t_{eh})$ at least the threshold in the table, so the next row applies. The last row is unconditional.

Let $N$ be the sum of the ten rounded cut vectors in the successful row. The [same strictness argument as for three varying axes](../three/README.md#weighted-rounding) gives
$$
 \lambda\cdot(N+b-8\mathbf1)>0 \tag{1}
$$
for every weight $\lambda$ of this profile. The [remaining finite argument](finite.md) excludes this for every multiset of ten cuts.
