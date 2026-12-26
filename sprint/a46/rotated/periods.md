# E8 rows and examples with few translation periods

Use [the row coordinates](README.md) $(x,y)$ for the plane and write the internal coordinates as $u_1,\ldots,u_7$. On a fixed row use the eight coordinates $v=(x,u)$.

## Every parallel row is an E8 layer

Put
$$
 D_8=\{z\in\mathbb Z^8:\ \textstyle\sum_i z_i=0\bmod2\},\qquad
 E_\pm=D_8\ \cup\ (\mathbf1/2+b_\pm+D_8),\qquad b_+=0,\quad b_-=e_x.
$$
Thus $E_+$ is $E_8$ in standard coordinates, and reflection of $x$ gives $E_-$. For the row with class $A=t+U\mathbb Z^7$ at integer $x$, take parity zero to mean $t+UD_7$. With parity zero at $x=0$, alternating the parities at successive integer values of $x$ yields the translate $(0,t)+(1\oplus U)D_8$. At $x=1/2$ the two possible parities in $A^*$ give precisely the choices $E_+,E_-$ for the full row. An initial parity one at $x=0$ just changes $t$ by a unit column of $U$. Thus every such row is a translate of a rotated $E_8$ lattice.

Adjacent layers must have distance at least one in the common eight-dimensional space. By [the transition rule](README.md) this condition is exact for all allowed frames and translates. In fact every point in either layer has distance exactly one from the other. At an aligned $x$, a displacement of fractional weight four permits either parity at unit distance by rounding ties. An integral displacement requires the other parity, also at unit distance. The argument works in each direction since it applies to the packing in reflected row order.

## An example with 48 shortest period vectors

Let $S$ be any four-subset of the seven internal coordinate indices. Let $Q_S$ be the orthogonal transformation $I-J/2$ on $S$, with $J$ the four-by-four all-ones matrix, and the identity elsewhere in the eight coordinates. Take $t_S$ supported on four internal coordinates, two in $S$ and two outside, with value $1/2$ on that support. Use the rows
$$
 P=E_+,\qquad P_S=t_S+Q_SE_-.
$$
These are classes and parity choices of the [disjoint transition example](README.md). Alternating $P,P_S$ gives a periodic packing of number density one.

The common period lattice of the two rows is
$$
 E_+\cap Q_SE_-=D_4(S)\oplus D_4(S^c),
$$
where $S^c$ includes $x$. To see this, for $z\in E_+$ put $l=\sum_{i\in S}z_i$, always integral. Applying $Q_S$ subtracts $l/2$ from each coordinate in $S$, leaving the others unchanged. For odd $l$ the result has both integral and half-odd entries, so cannot belong to $E_-$. For even $l$ the coordinate sum changes by $-2l$, and an all-half-odd point still has the wrong sum parity for $E_-$. The integral points with even $l$ are exactly the indicated lattice. As $Q_S$ is involutive this proves the formula.

A translation period of the full packing has integer $y$ component. An odd component would identify the two rows by translation, impossible since their period lattices differ. Therefore the full period lattice is
$$
 \big(D_4(S)\oplus D_4(S^c)\big)\oplus 2\mathbb Z e_y .
$$
It has exactly $2\cdot24=48$ vectors of length $\sqrt2$. Every packing by common-frame complete $D_7$ layers has at least the $4\binom72=84$ common internal periods of that length, regardless of shifts. Thus this example is inequivalent to every such packing even under arbitrary nine-dimensional isometries.

## An example with no period of length $\sqrt2$

Use all 35 four-subsets $S_1,\ldots,S_{35}$ once each in any order. Repeat the 70-row string
$$
 P,\ P_{S_1},\ P,\ P_{S_2},\ \ldots,\ P,\ P_{S_{35}}.
$$
Every transition has already been checked. The row lattices $Q_SE_-$ are distinct because their intersections with $E_+$ are distinct. Indeed a vector with two unit entries belongs to the displayed intersection exactly when the two coordinates are in the same part of the partition $\{S,S^c\}$. The part containing $x$ distinguishes $S^c$. Hence the vertical component of any period belongs to $70\mathbb Z$.

The full period lattice is
$$
 \left(2\mathbb Z^8+\mathbb Z\mathbf1\right)\oplus 70\mathbb Z e_y.
$$
In fact the horizontal intersection consists of the integral vectors of even total sum with even sum on every internal four-set. Comparing two four-sets differing in a single position forces all seven internal entries to have the same parity. The total sum condition gives the same parity for $x$. Conversely each such vector belongs to every required intersection. The shortest nonzero periods therefore have length two, with precisely sixteen vectors of that length.

The horizontal intersection just obtained is forced in every row pattern on this common grid. Each frame $U$ is half-integral orthogonal with row and column sums integral. In its coordinates the eight-dimensional vector $\mathbf1$ is integral with squared norm eight and hence even coordinate sum. It is a period of either $E_8$ choice. The vectors $2e_i$ in all eight coordinates are periods for the same reason.

## Finite check

Run `venv/bin/python -B sprint/a46/rotated/check.py` at repository root for the [integer residue check](check.py). It works modulo the horizontal periods $2\mathbb Z^8$ in doubled coordinates. For $Q_S E_-$ include the image of the source period lattice as well as the images of point representatives, since $Q_S$ can send a source period to the indicator of $S$ modulo $2\mathbb Z^8$. The [output](check.log) verifies both period calculations and checks the cross-row gaps for one transition, which gives the others by coordinate permutation.
